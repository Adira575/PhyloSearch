"""Directional Sankoff subtree views and fast local NNI scoring (NumPy).

For every directed edge (source -> blocked) we cache one array of shape
(patterns x states): the Sankoff costs of the subtree on the source side,
already carried across the edge, i.e. the message that ``blocked`` receives
from ``source``. A message only depends on the subtree behind ``source``, so
after an NNI only messages whose subtree contains the changed edge are dropped.
"""

from __future__ import annotations

from collections.abc import Mapping

import numpy as np

from .alignment import Alignment
from .nni import (
    NNIMove,
    all_moves,
    apply_move,
    internal_edges,
    internal_nodes,
    moves_for_edge,
    random_move,
)
from .parsimony import DNA_COST, cached_pattern_matrix, cost_array, edge_message
from .patterns import PatternMatrix
from .tree import Node, Tree


class DirectionalViews:
    """Lazily memoized Sankoff messages, one (patterns x states) array per directed edge."""

    def __init__(self, tree: Tree, alignment: Alignment,
                 cost_matrix: Mapping[str, Mapping[str, float]] = DNA_COST,
                 patterns: PatternMatrix | None = None):
        self.tree = tree
        self.alignment = alignment
        self.states, self.cost_array = cost_array(cost_matrix)
        self.cost = cost_matrix
        self.patterns = patterns if patterns is not None else cached_pattern_matrix(
            alignment, self.states)
        self.leaf_nodes = {label: node for node, label in tree.labels.items()}
        if patterns is None and set(self.leaf_nodes) != set(alignment.taxa):
            raise ValueError("Tree leaves and alignment taxa must match.")
        self.cache: dict[tuple[Node, Node], np.ndarray] = {}

    def invalidate(self) -> None:
        """Invalidate all cached messages."""
        self.cache.clear()

    def invalidate_after_nni(self, move: NNIMove) -> None:
        """Update the cache after ``move`` was applied to ``self.tree``.

        The two swapped subtrees are unchanged, so their messages are re-keyed
        to their new neighbour. Every message whose source side contains the
        central edge (all edges directed away from it) is dropped.
        """
        u, v = move.left, move.right
        a, c = move.left_subtree, move.right_subtree
        moved_a, moved_c = self.cache.pop((a, u), None), self.cache.pop((c, v), None)
        # Drop possibly stale entries for the two new edges before re-keying.
        self.cache.pop((a, v), None)
        self.cache.pop((c, u), None)
        if moved_a is not None:
            self.cache[(a, v)] = moved_a
        if moved_c is not None:
            self.cache[(c, u)] = moved_c
        adjacency = self.tree.adjacency
        self.cache.pop((u, v), None)
        self.cache.pop((v, u), None)
        stack = [(u, v), (v, u)]
        while stack:
            node, parent = stack.pop()
            for child in adjacency[node]:
                if child != parent:
                    self.cache.pop((node, child), None)
                    stack.append((child, node))

    def message(self, source: Node, blocked: Node) -> np.ndarray:
        """(patterns x states) costs that ``blocked`` receives from the subtree at ``source``."""
        cached = self.cache.get((source, blocked))
        if cached is not None:
            return cached
        # Iterative post-order over the missing messages (no recursion limit).
        adjacency, cache = self.tree.adjacency, self.cache
        stack = [(source, blocked, False)]
        while stack:
            node, parent, expanded = stack.pop()
            if (node, parent) in cache:
                continue
            children = [child for child in adjacency[node] if child != parent]
            if not expanded and children:
                stack.append((node, parent, True))
                stack.extend((child, node, False) for child in children
                             if (child, node) not in cache)
                continue
            cache[(node, parent)] = edge_message(self._vector(node, children), self.cost_array)
        return cache[(source, blocked)]

    def _vector(self, node: Node, children) -> np.ndarray:
        if not children:
            return self.patterns.leaf_cost(self.tree.labels[node])
        return sum(self.cache[(child, node)] for child in children)

    def view(self, source: Node, blocked: Node) -> np.ndarray:
        """(patterns x states) Sankoff vector of the subtree at ``source`` (not carried over the edge)."""
        children = [child for child in self.tree.adjacency[source] if child != blocked]
        for child in children:
            self.message(child, source)
        return self._vector(source, children)

    def score(self) -> float:
        """Score the current tree from the three messages arriving at an internal node."""
        root = next(node for node, neighbours in self.tree.adjacency.items()
                    if len(neighbours) > 1)
        total = sum(self.message(child, root) for child in self.tree.adjacency[root])
        return float(total.min(axis=1) @ self.patterns.weights)

    def _current_parent(self, x: Node, u: Node, v: Node) -> Node:
        """Return the endpoint of edge (u, v) that x is attached to in the current tree."""
        return u if x in self.tree.adjacency[u] else v

    def nni_score(self, u: Node, v: Node, a: Node, b: Node, c: Node, d: Node) -> float:
        """Score a topology with (a,b) attached to u and (c,d) attached to v.

        The NNI has not been applied yet, so one subtree of each pair still hangs
        on the other endpoint of the central edge. Each subtree message must be
        taken towards its *current* neighbour.
        """
        at_u = (self.message(a, self._current_parent(a, u, v))
                + self.message(b, self._current_parent(b, u, v)))
        at_v = (self.message(c, self._current_parent(c, u, v))
                + self.message(d, self._current_parent(d, u, v)))
        total = at_u + edge_message(at_v, self.cost_array)
        return float(total.min(axis=1) @ self.patterns.weights)

    def insertion_score(self, u: Node, v: Node, leaf_vector: np.ndarray) -> float:
        """Score after attaching a new leaf (given as patterns x states) onto edge u-v."""
        total = (self.message(u, v) + self.message(v, u)
                 + edge_message(leaf_vector, self.cost_array))
        return float(total.min(axis=1) @ self.patterns.weights)


class FastNNIProvider:
    """Stateful fast NNI evaluator that reuses unaffected directional views.

    The searches use the move interface (``all_moves``/``random_move``,
    ``score_move``, ``apply``). Calling the provider with a tree returns
    (candidate tree, score) pairs with one copied tree per neighbour; that
    is kept for enumeration and for the views-vs-full comparison only."""

    def __init__(self, tree: Tree, alignment: Alignment,
                 cost_matrix: Mapping[str, Mapping[str, float]] = DNA_COST):
        self.tree = tree
        self.alignment = alignment
        self.cost_matrix = cost_matrix
        self.views = DirectionalViews(tree, alignment, cost_matrix)
        self.candidate_moves: dict[int, NNIMove] = {}
        self._internal_nodes: list[Node] | None = None

    # Move interface used by all three search modes: score moves from four
    # cached messages without applying them, change the tree in place only for
    # an accepted move. No tree copies, no full rescoring.

    def reset(self, tree: Tree) -> None:
        """Work on ``tree`` (in place) from now on; drops all cached messages."""
        self.tree = tree
        self.views.tree = tree
        self.views.invalidate()
        self.candidate_moves = {}
        self._internal_nodes = None

    def score(self) -> float:
        """Parsimony score of the current tree."""
        return self.views.score()

    def random_move(self, rng) -> NNIMove | None:
        """A uniformly random NNI move of the current tree (None if there is none)."""
        if self._internal_nodes is None:
            self._internal_nodes = internal_nodes(self.tree)
        return random_move(self.tree, rng, self._internal_nodes)

    def all_moves(self) -> list[NNIMove]:
        """All 2(n-3) NNI moves of the current tree."""
        if self._internal_nodes is None:
            self._internal_nodes = internal_nodes(self.tree)
        return all_moves(self.tree, self._internal_nodes)

    def score_move(self, move: NNIMove) -> float:
        """Score of the current tree after ``move``, without applying it."""
        u, v, a, c = move.left, move.right, move.left_subtree, move.right_subtree
        adjacency = self.tree.adjacency
        b = next(x for x in adjacency[u] if x != v and x != a)
        d = next(x for x in adjacency[v] if x != u and x != c)
        # After the swap: b and c hang on u, a and d hang on v.
        return self.views.nni_score(u, v, b, c, a, d)

    def apply(self, move: NNIMove) -> None:
        """Apply ``move`` to the current tree in place and update the cache."""
        apply_move(self.tree, move, validate=False)
        self.views.invalidate_after_nni(move)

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
