"""Nearest-neighbour interchange (NNI) moves on unrooted binary trees."""

from dataclasses import dataclass
from itertools import combinations
from typing import Iterator

from .tree import Node, Tree


@dataclass(frozen=True)
class NNIMove:
    """Swap one incident subtree across an internal edge."""

    left: Node
    right: Node
    left_subtree: Node
    right_subtree: Node


def internal_edges(tree: Tree) -> tuple[tuple[Node, Node], ...]:
    """Return each internal edge once, in stable order."""
    tree.validate()
    edges = []
    for u, neighbours in tree.adjacency.items():
        if len(neighbours) != 3:
            continue
        for v in neighbours:
            if len(tree.adjacency[v]) == 3 and str(u) < str(v):
                edges.append((u, v))
    return tuple(sorted(edges, key=lambda edge: (str(edge[0]), str(edge[1]))))


def moves_for_edge(tree: Tree, u: Node, v: Node) -> tuple[NNIMove, NNIMove]:
    """Return the two alternative NNI arrangements around internal edge u-v."""
    if v not in tree.adjacency.get(u, set()):
        raise ValueError("The requested edge does not exist.")
    if len(tree.adjacency[u]) != 3 or len(tree.adjacency[v]) != 3:
        raise ValueError("NNI requires an edge joining two degree-three nodes.")
    left = sorted((x for x in tree.adjacency[u] if x != v), key=str)
    right = sorted((x for x in tree.adjacency[v] if x != u), key=str)
    return (
        NNIMove(u, v, left[0], right[0]),
        NNIMove(u, v, left[0], right[1]),
    )


def apply_move(tree: Tree, move: NNIMove, *, validate: bool = True) -> None:
    """Apply an NNI move in place (``validate=False`` skips the O(n) tree check)."""
    u, v, a, c = move.left, move.right, move.left_subtree, move.right_subtree
    if v not in tree.adjacency.get(u, set()) or a not in tree.adjacency[u] or c not in tree.adjacency[v]:
        raise ValueError("NNI move is not valid for this tree.")
    tree.remove_edge(u, a)
    tree.remove_edge(v, c)
    tree.add_edge(u, c)
    tree.add_edge(v, a)
    if validate:
        tree.validate()


def undo_move(tree: Tree, move: NNIMove, *, validate: bool = True) -> None:
    """Undo a previously applied NNI move in place."""
    u, v, a, c = move.left, move.right, move.left_subtree, move.right_subtree
    tree.remove_edge(u, c)
    tree.remove_edge(v, a)
    tree.add_edge(u, a)
    tree.add_edge(v, c)
    if validate:
        tree.validate()


def internal_nodes(tree: Tree) -> list[Node]:
    """Degree-three nodes in stable order. NNI moves never change this set."""
    return sorted((node for node, nbrs in tree.adjacency.items() if len(nbrs) == 3), key=str)


def all_moves(tree: Tree, nodes: list[Node] | None = None) -> list[NNIMove]:
    """All 2(n-3) NNI moves of ``tree`` without copying it, in the same order
    as ``internal_edges``/``moves_for_edge``. ``nodes`` should be
    ``internal_nodes(tree)`` (computed once by the caller)."""
    if nodes is None:
        nodes = internal_nodes(tree)
    adjacency, moves = tree.adjacency, []
    for u in nodes:
        for v in sorted(adjacency[u], key=str):
            if len(adjacency[v]) != 3 or not str(u) < str(v):
                continue
            left = sorted((x for x in adjacency[u] if x != v), key=str)
            right = sorted((x for x in adjacency[v] if x != u), key=str)
            moves.append(NNIMove(u, v, left[0], right[0]))
            moves.append(NNIMove(u, v, left[0], right[1]))
    return moves


def random_move(tree: Tree, rng, nodes: list[Node] | None = None) -> NNIMove | None:
    """Draw one NNI move uniformly from the 2(n-3) moves of ``tree`` in O(1).

    An internal edge is drawn by picking a random internal node and a random
    neighbour, retrying while the neighbour is a leaf; every internal edge is
    then equally likely (each can be reached from both endpoints). One of the
    two alternative arrangements is chosen with probability 1/2. ``nodes``
    should be ``internal_nodes(tree)`` (computed once by the caller).
    Returns None for trees without an internal edge (fewer than four leaves).
    """
    if nodes is None:
        nodes = internal_nodes(tree)
    if len(nodes) < 2:
        return None
    adjacency = tree.adjacency
    while True:
        u = nodes[rng.randrange(len(nodes))]
        v = sorted(adjacency[u], key=str)[rng.randrange(3)]
        if len(adjacency[v]) == 3:
            break
    left = sorted((x for x in adjacency[u] if x != v), key=str)
    right = sorted((x for x in adjacency[v] if x != u), key=str)
    return NNIMove(u, v, left[0], right[rng.randrange(2)])


def nni_neighbours(tree: Tree) -> Iterator[tuple[NNIMove, Tree]]:
    """Yield the two distinct NNI neighbours for every internal edge."""
    for u, v in internal_edges(tree):
        for move in moves_for_edge(tree, u, v):
            candidate = tree.copy()
            apply_move(candidate, move)
            yield move, candidate


def nni_neighbourhood(tree: Tree) -> tuple[Tree, ...]:
    """Return all NNI neighbours; an unrooted binary n-taxon tree has 2(n-3)."""
    return tuple(candidate for _, candidate in nni_neighbours(tree))
