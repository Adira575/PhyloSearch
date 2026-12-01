"""Exhaustive enumeration of unrooted labelled binary trees (small n only)."""

from __future__ import annotations

from itertools import combinations

from .tree import Tree


def all_unrooted_binary_trees(taxa: list[str]):
    """Yield each unrooted labelled binary topology once by incremental insertion.

    Intended for validation on up to eight taxa, not production-scale searches.
    """
    if len(taxa) < 3 or len(set(taxa)) != len(taxa):
        raise ValueError("Provide at least three unique taxon labels.")
    first = taxa[:3]
    tree = Tree()
    tree.add_node("e0")
    for i, taxon in enumerate(first):
        leaf = f"taxon_{taxon}"
        tree.add_node(leaf, taxon)
        tree.add_edge("e0", leaf)
    trees = [tree]
    for index, taxon in enumerate(taxa[3:], start=1):
        next_trees = []
        seen = set()
        for old in trees:
            for u, neighbours in old.adjacency.items():
                for v in neighbours:
                    if str(u) >= str(v):
                        continue
                    candidate = old.copy()
                    candidate.remove_edge(u, v)
                    internal = f"e{index}_{len(next_trees)}"
                    leaf = f"taxon_{taxon}"
                    candidate.add_node(internal)
                    candidate.add_node(leaf, taxon)
                    candidate.add_edge(u, internal)
                    candidate.add_edge(v, internal)
                    candidate.add_edge(internal, leaf)
                    key = _canonical_splits(candidate)
                    if key not in seen:
                        seen.add(key)
                        next_trees.append(candidate)
        trees = next_trees
    yield from trees


def _canonical_splits(tree: Tree):
    from .metrics import _splits
    return tuple(sorted((tuple(sorted(split)) for split in _splits(tree))))
