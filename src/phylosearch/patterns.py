"""Compression of identical alignment columns."""

from collections import Counter
from dataclasses import dataclass

from .alignment import Alignment


@dataclass(frozen=True)
class SitePattern:
    states: tuple[str, ...]
    weight: int


def compress_patterns(alignment: Alignment) -> tuple[SitePattern, ...]:
    """Return unique site patterns in taxon order, retaining multiplicities."""
    counts: Counter[tuple[str, ...]] = Counter()
    for site in range(alignment.n_sites):
        counts[tuple(sequence[site].upper() for sequence in alignment.sequences.values())] += 1
    return tuple(SitePattern(states, weight) for states, weight in counts.items())
