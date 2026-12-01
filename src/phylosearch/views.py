"""Directional Sankoff subtree views and fast local NNI scoring."""

from __future__ import annotations

from collections.abc import Mapping

from .alignment import Alignment
from .nni import internal_edges, moves_for_edge, apply_move
from .parsimony import DNA_COST
from .patterns import compress_patterns
from .tree import Node, Tree


class DirectionalViews:
    """Lazily memoized Sankoff vectors for directed edges and site patterns.

    Each message stores the cost vector for the component on the source side
    of (source, blocked), conditional on the source endpoint's state.
    """

    def __init__(self, tree: Tree, alignment: Alignment,
                 cost_matrix: Mapping[str, Mapping[str, float]] = DNA_COST):
        self.tree = tree
        self.alignment = alignment
        self.cost = cost_matrix
        self.states = tuple(cost_matrix)
        self.patterns = compress_patterns(alignment)
        self.leaf_nodes = {label: node for node, label in tree.labels.items()}
        if set(self.leaf_nodes) != set(alignment.taxa):
            raise ValueError("Tree leaves and alignment taxa must match.")
        self.cache: dict[tuple[Node, Node, int], tuple[float, ...]] = {}

    def invalidate(self) -> None:
        """Invalidate cached messages after a topology edit."""
        self.cache.clear()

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

    def nni_score(self, u: Node, v: Node, a: Node, b: Node, c: Node, d: Node) -> float:
        """Score a topology with (a,b) attached to u and (c,d) attached to v."""
        total = 0.0
        for i, pattern in enumerate(self.patterns):
            va, vb = self.view(a, u, i), self.view(b, u, i)
            vc, vd = self.view(c, v, i), self.view(d, v, i)
            best = min(
                va[x] + vb[x] + float(self.cost[sx][sy]) + vc[y] + vd[y]
                for x, sx in enumerate(self.states)
                for y, sy in enumerate(self.states)
            )
            total += best * pattern.weight
        return total


def fast_nni_neighbours(tree: Tree, alignment: Alignment,
                        cost_matrix: Mapping[str, Mapping[str, float]] = DNA_COST):
    """Yield (move, candidate_tree, score) using four cached directional views."""
    views = DirectionalViews(tree, alignment, cost_matrix)
    for u, v in internal_edges(tree):
        left = sorted((x for x in tree.adjacency[u] if x != v), key=str)
        right = sorted((x for x in tree.adjacency[v] if x != u), key=str)
        for move in moves_for_edge(tree, u, v):
            candidate = tree.copy()
            apply_move(candidate, move)
            if move.right_subtree == right[0]:
                score = views.nni_score(u, v, left[1], right[0],
                                        left[0], right[1])
            else:
                score = views.nni_score(u, v, left[1], right[1],
                                        left[0], right[0])
            yield move, candidate, score
