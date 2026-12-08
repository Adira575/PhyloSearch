"""Directional Sankoff subtree views and fast local NNI scoring."""

from __future__ import annotations

from collections.abc import Mapping

from .alignment import Alignment
from .nni import NNIMove, internal_edges, moves_for_edge, apply_move
from .parsimony import DNA_COST
from .patterns import compress_patterns
from .tree import Node, Tree


class DirectionalViews:
    """Lazily memoized Sankoff vectors for directed edges and site patterns."""

    def __init__(self, tree: Tree, alignment: Alignment,
                 cost_matrix: Mapping[str, Mapping[str, float]] = DNA_COST):
        self.tree = tree
        self.alignment = alignment
        self.cost = cost_matrix
        self.states = tuple(cost_matrix)
        if not self.states or any(set(cost_matrix[state]) != set(self.states)
                                  for state in self.states):
            raise ValueError("Cost matrix must be non-empty and square.")
        if any(float(cost_matrix[a][b]) < 0 for a in self.states for b in self.states):
            raise ValueError("Parsimony transition costs must be non-negative.")
        if any(float(cost_matrix[a][b]) != float(cost_matrix[b][a])
               for a in self.states for b in self.states):
            raise ValueError("Unrooted-tree scoring requires a symmetric cost matrix.")
        self.patterns = compress_patterns(alignment)
        self.leaf_nodes = {label: node for node, label in tree.labels.items()}
        if set(self.leaf_nodes) != set(alignment.taxa):
            raise ValueError("Tree leaves and alignment taxa must match.")
        self.cache: dict[tuple[Node, Node, int], tuple[float, ...]] = {}

    def invalidate(self) -> None:
        """Invalidate all cached messages."""
        self.cache.clear()

    def invalidate_after_nni(self, move: NNIMove) -> None:
        """Invalidate messages whose source-side component intersects the edited edge."""
        u, v = move.left, move.right
        retained = {}
        for (source, blocked, pattern_index), vector in self.cache.items():
            if blocked not in self.tree.adjacency.get(source, set()):
                continue
            component, stack = set(), [source]
            while stack:
                node = stack.pop()
                if node in component:
                    continue
                component.add(node)
                stack.extend(child for child in self.tree.adjacency[node]
                             if child != blocked and child not in component)
            if u not in component and v not in component:
                retained[(source, blocked, pattern_index)] = vector
        self.cache = retained

    def view(self, source: Node, blocked: Node, pattern_index: int) -> tuple[float, ...]:
        key = (source, blocked, pattern_index)
        if key in self.cache:
            return self.cache[key]
        pattern = self.patterns[pattern_index]
        observed = dict(zip(self.alignment.taxa, pattern.states))
        if source in self.leaf_nodes.values():
            symbol = observed[self.tree.labels[source]]
            allowed = self.states if symbol in "N?-X" or symbol not in self.states else (symbol,)
            vector = tuple(0.0 if state in allowed else float("inf") for state in self.states)
        else:
            children = [node for node in self.tree.adjacency[source] if node != blocked]
            child_vectors = [self.view(child, source, pattern_index) for child in children]
            vector = tuple(
                sum(min(float(self.cost[state][child_state]) + child_vector[j]
                        for j, child_state in enumerate(self.states))
                    for child_vector in child_vectors)
                for state in self.states
            )
        self.cache[key] = vector
        return vector

    def score(self) -> float:
        """Score the current tree from its three root-side directional messages."""
        root = next(node for node, neighbours in self.tree.adjacency.items()
                    if len(neighbours) > 1)
        total = 0.0
        for i, pattern in enumerate(self.patterns):
            vectors = [self.view(child, root, i) for child in self.tree.adjacency[root]]
            best = min(
                sum(min(float(self.cost[state][child_state]) + vectors[k][j]
                        for j, child_state in enumerate(self.states))
                    for k, _ in enumerate(vectors))
                for state in self.states
            )
            total += best * pattern.weight
        return total

    def _current_parent(self, x: Node, u: Node, v: Node) -> Node:
        """Return the endpoint of edge (u, v) that x is attached to in the current tree."""
        return u if x in self.tree.adjacency[u] else v

    def nni_score(self, u: Node, v: Node, a: Node, b: Node, c: Node, d: Node) -> float:
        """Score a topology with (a,b) attached to u and (c,d) attached to v.

        The NNI has not been applied yet, so one subtree of each pair still hangs
        on the other endpoint of the central edge. Each subtree view must be
        blocked at its *current* neighbour, otherwise the recursion runs through
        the whole tree and the score (and the cache) is wrong.
        """
        total = 0.0
        for i, pattern in enumerate(self.patterns):
            va = self.view(a, self._current_parent(a, u, v), i)
            vb = self.view(b, self._current_parent(b, u, v), i)
            vc = self.view(c, self._current_parent(c, u, v), i)
            vd = self.view(d, self._current_parent(d, u, v), i)
            ua = [min(float(self.cost[sx][sa]) + va[j]
                      for j, sa in enumerate(self.states)) for sx in self.states]
            ub = [min(float(self.cost[sx][sb]) + vb[j]
                      for j, sb in enumerate(self.states)) for sx in self.states]
            vc_at_v = [min(float(self.cost[sy][sc]) + vc[j]
                           for j, sc in enumerate(self.states)) for sy in self.states]
            vd_at_v = [min(float(self.cost[sy][sd]) + vd[j]
                           for j, sd in enumerate(self.states)) for sy in self.states]
            best = min(
                ua[x] + ub[x] + float(self.cost[sx][sy]) + vc_at_v[y] + vd_at_v[y]
                for x, sx in enumerate(self.states)
                for y, sy in enumerate(self.states)
            )
            total += best * pattern.weight
        return total


class FastNNIProvider:
    """Stateful fast NNI evaluator that reuses unaffected directional views."""

    def __init__(self, tree: Tree, alignment: Alignment,
                 cost_matrix: Mapping[str, Mapping[str, float]] = DNA_COST):
        self.tree = tree
        self.alignment = alignment
        self.cost_matrix = cost_matrix
        self.views = DirectionalViews(tree, alignment, cost_matrix)
        self.candidate_moves: dict[int, NNIMove] = {}

    def __call__(self, tree: Tree) -> list[tuple[Tree, float]]:
        if tree is not self.tree:
            move = self.candidate_moves.get(id(tree))
            self.views.tree = tree
            if move is None:
                self.views.invalidate()
            else:
                self.views.invalidate_after_nni(move)
            self.tree = tree
        self.candidate_moves = {}
        results = []
        for u, v in internal_edges(tree):
            left = sorted((x for x in tree.adjacency[u] if x != v), key=str)
            right = sorted((x for x in tree.adjacency[v] if x != u), key=str)
            for move in moves_for_edge(tree, u, v):
                candidate = tree.copy()
                apply_move(candidate, move)
                if move.right_subtree == right[0]:
                    score = self.views.nni_score(u, v, left[1], right[0],
                                                 left[0], right[1])
                else:
                    score = self.views.nni_score(u, v, left[1], right[1],
                                                 left[0], right[0])
                self.candidate_moves[id(candidate)] = move
                results.append((candidate, score))
        return results


def fast_nni_neighbours(tree: Tree, alignment: Alignment,
                        cost_matrix: Mapping[str, Mapping[str, float]] = DNA_COST):
    """Yield (move, candidate tree, score) using four cached directional views."""
    provider = FastNNIProvider(tree, alignment, cost_matrix)
    for candidate, score in provider(tree):
        yield provider.candidate_moves[id(candidate)], candidate, score
