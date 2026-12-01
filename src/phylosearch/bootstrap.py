"""Parsimony bootstrap as an optional project extension."""

from __future__ import annotations

import random
from collections import Counter
from dataclasses import dataclass

from .alignment import Alignment
from .metrics import _splits
from .parsimony import DNA_COST
from .search import SearchResult, search_with_restarts
from .tree import Tree


@dataclass
class BootstrapResult:
    reference: SearchResult
    split_support: dict[frozenset[str], float]
    replicate_trees: list[Tree]


def parsimony_bootstrap(alignment: Alignment, *, replicates: int = 100,
                        mode: str = "hill", restarts: int = 2,
                        max_evaluations: int = 2000, seed: int = 1,
                        cost_matrix=DNA_COST) -> BootstrapResult:
    """Estimate internal-split support by site-resampling and parsimony search.

    The reference tree is inferred from the original alignment. Every replicate
    samples alignment columns with replacement and infers an independent tree.
    """
    if replicates < 1:
        raise ValueError("replicates must be at least one.")
    rng = random.Random(seed)
    reference = search_with_restarts(
        alignment, mode=mode, restarts=restarts, max_evaluations=max_evaluations,
        seed=rng.randrange(2**32), cost_matrix=cost_matrix
    )
    counts: Counter[frozenset[str]] = Counter()
    trees = []
    for _ in range(replicates):
        columns = [rng.randrange(alignment.n_sites) for _ in range(alignment.n_sites)]
        sample = Alignment({
            taxon: "".join(sequence[i] for i in columns)
            for taxon, sequence in alignment.sequences.items()
        })
        result = search_with_restarts(
            sample, mode=mode, restarts=restarts, max_evaluations=max_evaluations,
            seed=rng.randrange(2**32), cost_matrix=cost_matrix
        )
        trees.append(result.tree)
        counts.update(_splits(result.tree))
    support = {split: 100.0 * count / replicates for split, count in counts.items()}
    for split in _splits(reference.tree):
        support.setdefault(split, 0.0)
    return BootstrapResult(reference, support, trees)


def write_bootstrap_tsv(result: BootstrapResult, path: str) -> None:
    """Write one row per split in the reference tree."""
    reference_splits = sorted(_splits(result.reference.tree),
                              key=lambda split: (len(split), tuple(sorted(split))))
    with open(path, "w", encoding="utf-8") as handle:
        handle.write("split_taxa\tsupport_percent\n")
        for split in reference_splits:
            handle.write(f"{','.join(sorted(split))}\t{result.split_support.get(split, 0.0):.2f}\n")
