"""Tree comparison metrics used by correctness tests and experiments."""

from __future__ import annotations

from .tree import Tree


def _splits(tree: Tree) -> set[frozenset[str]]:
    tree.validate()
    taxa = {tree.labels[leaf] for leaf in tree.leaves}
    result = set()
    for u, neighbours in tree.adjacency.items():
        for v in neighbours:
            if str(u) >= str(v):
                continue
            if len(tree.adjacency[u]) == len(tree.adjacency[v]) == 3:
                side = set()
                stack = [(u, v)]
                seen = {v}
                while stack:
                    node, parent = stack.pop()
                    if node in tree.labels:
                        side.add(tree.labels[node])
                    for child in tree.adjacency[node]:
                        if child != parent and child not in seen:
                            seen.add(child)
                            stack.append((child, node))
                other = taxa - side
                canonical = min((frozenset(side), frozenset(other)),
                                key=lambda part: (len(part), tuple(sorted(part))))
                result.add(canonical)
    return result


def robinson_foulds(tree_a: Tree, tree_b: Tree, *, normalized: bool = False) -> float:
    """Unrooted Robinson-Foulds distance for trees on the same taxa."""
    taxa_a = {tree_a.labels[leaf] for leaf in tree_a.leaves}
    taxa_b = {tree_b.labels[leaf] for leaf in tree_b.leaves}
    if taxa_a != taxa_b:
        raise ValueError("RF distance requires identical taxon sets.")
    distance = len(_splits(tree_a) ^ _splits(tree_b))
    maximum = max(1, 2 * (len(taxa_a) - 3))
    return distance / maximum if normalized else float(distance)
