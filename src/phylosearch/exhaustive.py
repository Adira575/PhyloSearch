"""Exhaustive enumeration of unrooted labelled binary trees (small n only)."""

from __future__ import annotations

from itertools import combinations

from .tree import Tree


def all_unrooted_binary_trees(taxa: list[str]):
    """Yield every unrooted labelled binary topology once by incremental insertion.

    This is exponential and intended for validation only (up to eight taxa).
    """
    if len(taxa) < 3 or len(set(taxa)) != len(taxa):
        raise ValueError("Provide at least three unique taxon labels.")
    tree = Tree()
    tree.add_node("e0")
    for taxon in taxa[:3]:
        leaf = f"taxon_{taxon}"
        tree.add_node(leaf, taxon)
        tree.add_edge("e0", leaf)
    trees = [tree]
    for index, taxon in enumerate(taxa[3:], start=1):
        next_trees, seen = [], set()
        for old in trees:
            edges = [(u, v) for u, ns in old.adjacency.items() for v in ns if str(u) < str(v)]
            for u, v in edges:
                candidate = old.copy()
                candidate.remove_edge(u, v)
                internal, leaf = f"e{index}_{len(next_trees)}", f"taxon_{taxon}"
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


def exhaustive_optimum(alignment, cost_matrix=None) -> tuple[float, Tree]:
    """Return the minimum Sankoff score and one optimal tree for at most eight taxa."""
    from .parsimony import DNA_COST, sankoff_score

    if len(alignment.taxa) > 8:
        raise ValueError("Exhaustive optimum is restricted to at most eight taxa.")
    best_score, best_tree = float("inf"), None
    for tree in all_unrooted_binary_trees(list(alignment.taxa)):
        score = sankoff_score(tree, alignment, cost_matrix or DNA_COST)
        if score < best_score:
            best_score, best_tree = score, tree
    assert best_tree is not None
    return best_score, best_tree


def _canonical_splits(tree: Tree):
    from .metrics import _splits
    return tuple(sorted((tuple(sorted(split)) for split in _splits(tree))))
