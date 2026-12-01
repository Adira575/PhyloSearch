"""Directional Sankoff subtree views and fast local NNI scoring."""

from __future__ import annotations

from collections.abc import Mapping

from .alignment import Alignment
from .parsimony import DNA_COST
from .patterns import compress_patterns
from .tree import Node, Tree


class DirectionalViews:
    """Memoized Sankoff vectors for every directed edge and compressed pattern.

    A vector is the minimum cost of the component on the source side of an edge,
    conditional on the state at the source endpoint. Cache entries are computed
    only when requested. A topology edit currently invalidates the cache globally;
    this conservative policy guarantees correctness and is a baseline for later
    path-local invalidation.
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
        """Invalidate cached directional messages after a topology change."""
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
                sum(min(self.cost[state][child_state] + child_vector[j]
                        for j, child_state in enumerate(self.states))
                    for child_vector in child_vectors)
                for state in self.states
            )
        self.cache[key] = vector
        return vector

    def score(self) -> float:
        total = 0.0
        root = next(node for node, neighbours in self.tree.adjacency.items()
                    if len(neighbours) > 1)
        for i, pattern in enumerate(self.patterns):
            vector = self.view(root, next(iter(self.tree.adjacency[root])), i)
            # The root-side view omits one incident component; include it via
            # the full Sankoff recurrence over the remaining root branches.
            children = list(self.tree.adjacency[root])
            vectors = [self.view(child, root, i) for child in children]
            best = min(
                sum(min(self.cost[state][child_state] + vectors[k][j]
                        for j, child_state in enumerate(self.states))
                    for k, child_vector in enumerate(vectors))
                for state in self.states
            )
            total += best * pattern.weight
        return total

    def nni_score(self, u: Node, v: Node, a: Node, b: Node, c: Node, d: Node) -> float:
        """Score the topology (a,b)|(c,d) around central edge u-v from four views."""
        total = 0.0
        for i, pattern in enumerate(self.patterns):
            va, vb = self.view(a, u, i), self.view(b, u, i)
            vc, vd = self.view(c, v, i), self.view(d, v, i)
            best = min(
                va[x] + vb[x] + self.cost[sx][sy] + vc[y] + vd[y]
                for x, sx in enumerate(self.states)
                for y, sy in enumerate(self.states)
            )
            total += best * pattern.weight
        return total
