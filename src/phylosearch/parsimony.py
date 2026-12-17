"""Sankoff and Fitch parsimony scores for a fixed unrooted tree (NumPy).

All site patterns are processed at once: a subtree is represented by an array
of shape (patterns x states) and one Sankoff step is

    parent[p, x] = sum over children of  min_y ( cost[x, y] + child[p, y] ).
"""

from __future__ import annotations

import weakref
from collections.abc import Mapping

import numpy as np

from .alignment import Alignment
from .patterns import DNA_STATES, PatternMatrix, pattern_matrix
from .tree import Node, Tree

DNA_COST = {a: {b: (0 if a == b else 1) for b in DNA_STATES} for a in DNA_STATES}
UNKNOWN = set("N?-X")

CostMatrix = Mapping[str, Mapping[str, float]]


def cost_array(cost: CostMatrix) -> tuple[tuple[str, ...], np.ndarray]:
    """Validate a nested-dict cost matrix and return (states, k x k float array)."""
    states = tuple(cost)
    if not states or any(set(cost[state]) != set(states) for state in states):
        raise ValueError("Cost matrix must be non-empty and square.")
    matrix = np.array([[float(cost[a][b]) for b in states] for a in states])
    if (matrix < 0).any():
        raise ValueError("Parsimony transition costs must be non-negative.")
    if not np.array_equal(matrix, matrix.T):
        raise ValueError("Unrooted-tree scoring requires a symmetric cost matrix.")
    return states, matrix


# Pattern compression is cached per alignment object, because search,
# exhaustive enumeration and bootstrap score many trees on the same alignment.
_PATTERN_CACHE: dict[tuple[int, tuple[str, ...]], tuple[weakref.ref, PatternMatrix]] = {}


def cached_pattern_matrix(alignment: Alignment, states: tuple[str, ...]) -> PatternMatrix:
    key = (id(alignment), tuple(states))
    entry = _PATTERN_CACHE.get(key)
    if entry is not None and entry[0]() is alignment:
        return entry[1]
    patterns = pattern_matrix(alignment, states)
    if len(_PATTERN_CACHE) > 256:
        for stale in [k for k, (ref, _) in _PATTERN_CACHE.items() if ref() is None]:
            del _PATTERN_CACHE[stale]
    _PATTERN_CACHE[key] = (weakref.ref(alignment), patterns)
    return patterns


def edge_message(vector: np.ndarray, cost: np.ndarray) -> np.ndarray:
    """Carry a (patterns x states) subtree array across one edge:
    result[p, x] = min_y cost[x, y] + vector[p, y].

    Running minimum over the k states y on (patterns x k) arrays; about five
    times faster than building and reducing a (patterns x k x k) array."""
    result = vector[:, 0:1] + cost[:, 0]
    for y in range(1, cost.shape[1]):
        np.minimum(result, vector[:, y:y + 1] + cost[:, y], out=result)
    return result


def _postorder(tree: Tree, root: Node) -> list[tuple[Node, Node | None]]:
    """(node, parent) pairs, children before parents, without recursion."""
    order, stack = [], [(root, None)]
    while stack:
        node, parent = stack.pop()
        order.append((node, parent))
        stack.extend((child, node) for child in tree.adjacency[node] if child != parent)
    order.reverse()
    return order


def sankoff_patterns(tree: Tree, patterns: PatternMatrix, cost: np.ndarray) -> float:
    """Weighted Sankoff score of ``tree`` on precomputed pattern arrays.

    The tree may contain only a subset of ``patterns.taxa`` (used by stepwise
    addition); missing taxa simply do not contribute.
    """
    root = next(node for node, neighbours in tree.adjacency.items() if len(neighbours) > 1)
    messages: dict[Node, np.ndarray] = {}
    root_vector = None
    for node, parent in _postorder(tree, root):
        if node in tree.labels and len(tree.adjacency[node]) == 1:
            vector = patterns.leaf_cost(tree.labels[node])
        else:
            vector = sum(messages.pop(child) for child in tree.adjacency[node] if child != parent)
        if parent is None:
            root_vector = vector
        else:
            messages[node] = edge_message(vector, cost)
    return float(root_vector.min(axis=1) @ patterns.weights)


def sankoff_score(tree: Tree, alignment: Alignment, cost: CostMatrix = DNA_COST) -> float:
    """Return the weighted parsimony score using Sankoff's post-order recurrence."""
    tree.validate()
    leaf_labels = {tree.labels[leaf] for leaf in tree.leaves}
    if leaf_labels != set(alignment.taxa):
        raise ValueError("Tree leaf labels must match alignment taxa exactly.")
    states, matrix = cost_array(cost)
    return sankoff_patterns(tree, cached_pattern_matrix(alignment, states), matrix)


def fitch_patterns(tree: Tree, patterns: PatternMatrix) -> int:
    """Weighted Fitch score with state bit masks (unit costs, independent of Sankoff).

    The unrooted tree is rooted on the edge to one leaf r: Fitch runs on the
    rest of the tree, and one more change is counted where the resulting set
    and r's set are disjoint.
    """
    leaf = next(node for node in tree.leaves)
    root = next(iter(tree.adjacency[leaf]))
    sets: dict[Node, np.ndarray] = {}
    changes = np.zeros(patterns.n_patterns, dtype=np.int64)
    for node, parent in _postorder(tree, root):
        if node == leaf:
            continue
        if len(tree.adjacency[node]) == 1:
            sets[node] = patterns.leaf_mask(tree.labels[node])
            continue
        children = [child for child in tree.adjacency[node] if child not in (parent, leaf)]
        current = sets.pop(children[0])
        for child in children[1:]:
            other = sets.pop(child)
            both = current & other
            empty = both == 0
            changes += empty
            current = np.where(empty, current | other, both)
        sets[node] = current
    changes += (sets[root] & patterns.leaf_mask(tree.labels[leaf])) == 0
    return int(changes @ patterns.weights)


def fitch_score(tree: Tree, alignment: Alignment) -> int:
    """Unit-cost Fitch score on A/C/G/T (IUPAC-aware), computed with bit masks."""
    tree.validate()
    leaf_labels = {tree.labels[leaf] for leaf in tree.leaves}
    if leaf_labels != set(alignment.taxa):
        raise ValueError("Tree leaf labels must match alignment taxa exactly.")
    return fitch_patterns(tree, cached_pattern_matrix(alignment, DNA_STATES))
