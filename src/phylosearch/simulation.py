"""Small reproducible DNA alignment simulator for known-tree experiments."""

from __future__ import annotations

import random

from .alignment import Alignment
from .tree import Node, Tree


def simulate_alignment(tree: Tree, *, n_sites: int = 500, seed: int = 1,
                       substitution_probability: float = 0.05) -> Alignment:
    """Simulate a simple symmetric four-state process along tree edges.

    This deliberately transparent simulator is useful for unit tests and smoke
    benchmarks. It is not a replacement for Seq-Gen or INDELible in the final study.
    """
    if n_sites < 1 or not 0 <= substitution_probability <= 1:
        raise ValueError("Invalid simulation parameters.")
    rng = random.Random(seed)
    states = "ACGT"
    root = next(node for node, neighbours in tree.adjacency.items() if len(neighbours) > 1)
    sequences: dict[str, list[str]] = {tree.labels[leaf]: [] for leaf in tree.leaves}
    for _ in range(n_sites):
        assigned: dict[Node, str] = {root: rng.choice(states)}

        def descend(node: Node, parent: Node) -> None:
            for child in tree.adjacency[node]:
                if child == parent:
                    continue
                parent_state = assigned[node]
                assigned[child] = (rng.choice([s for s in states if s != parent_state])
                                   if rng.random() < substitution_probability else parent_state)
                descend(child, node)

        descend(root, root)
        for leaf in tree.leaves:
            sequences[tree.labels[leaf]].append(assigned[leaf])
    return Alignment({taxon: "".join(chars) for taxon, chars in sequences.items()})
