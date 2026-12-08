"""Compression of identical alignment columns into a NumPy pattern matrix.

Identical alignment columns are collapsed into one *site pattern* with a
weight (its number of occurrences). For the vectorised Sankoff/Fitch code the
patterns are stored as arrays instead of tuples of letters:

* ``symbols``    (taxa x patterns) uint8 ASCII codes of the compressed columns,
* ``leaf_costs`` (taxa x patterns x states) float, 0.0 where a state is allowed
  for that taxon and pattern and ``inf`` otherwise (Sankoff leaf initialisation),
* ``leaf_masks`` (taxa x patterns) uint32 bit masks of the allowed states
  (Fitch leaf initialisation, bit i = ``states[i]``),
* ``weights``    (patterns,) int64 multiplicities.

So for one taxon, ``leaf_costs[t]`` is the requested (patterns x states) matrix.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property

import numpy as np

from .alignment import Alignment

DNA_STATES: tuple[str, ...] = ("A", "C", "G", "T")

# IUPAC nucleotide codes -> allowed bases (only used for the A/C/G/T alphabet).
IUPAC_DNA: dict[str, str] = {
    "A": "A", "C": "C", "G": "G", "T": "T", "U": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG",
}
# Gaps, missing data and any symbol outside the alphabet allow every state.


@dataclass(frozen=True)
class SitePattern:
    """One compressed column as letters (kept for code not yet ported to arrays)."""

    states: tuple[str, ...]
    weight: int


@dataclass(frozen=True, eq=False)
class PatternMatrix:
    """Compressed alignment as arrays; see the module docstring for the shapes."""

    taxa: tuple[str, ...]
    states: tuple[str, ...]
    symbols: np.ndarray
    weights: np.ndarray
    leaf_costs: np.ndarray
    leaf_masks: np.ndarray

    @property
    def n_patterns(self) -> int:
        return int(self.weights.shape[0])

    @property
    def n_states(self) -> int:
        return len(self.states)

    @property
    def n_sites(self) -> int:
        return int(self.weights.sum())

    @cached_property
    def taxon_index(self) -> dict[str, int]:
        return {taxon: i for i, taxon in enumerate(self.taxa)}

    def leaf_cost(self, taxon: str) -> np.ndarray:
        """(patterns x states) Sankoff initialisation for one taxon."""
        return self.leaf_costs[self.taxon_index[taxon]]

    def leaf_mask(self, taxon: str) -> np.ndarray:
        """(patterns,) Fitch bit masks for one taxon."""
        return self.leaf_masks[self.taxon_index[taxon]]

    def site_patterns(self) -> tuple[SitePattern, ...]:
        """The same patterns as letter tuples, in the same order."""
        return tuple(
            SitePattern(tuple(chr(code) for code in self.symbols[:, j]), int(self.weights[j]))
            for j in range(self.n_patterns)
        )


def allowed_states(symbol: str, states: tuple[str, ...]) -> tuple[str, ...]:
    """States a single alignment symbol stands for (IUPAC-aware for DNA)."""
    symbol = symbol.upper()
    if symbol in states:
        return (symbol,)
    if tuple(states) == DNA_STATES and symbol in IUPAC_DNA:
        return tuple(IUPAC_DNA[symbol])
    return tuple(states)


def pattern_matrix(alignment: Alignment,
                   states: tuple[str, ...] | list[str] = DNA_STATES) -> PatternMatrix:
    """Compress identical columns and build the leaf matrices for ``states``.

    Patterns keep the order of their first occurrence in the alignment, and
    rows follow ``alignment.taxa``.
    """
    states = tuple(state.upper() for state in states)
    if not states or len(set(states)) != len(states):
        raise ValueError("States must be non-empty and unique.")
    if len(states) > 32:
        raise ValueError("At most 32 states are supported (uint32 bit masks).")
    try:
        raw = np.array(
            [np.frombuffer(sequence.upper().encode("ascii"), dtype=np.uint8)
             for sequence in alignment.sequences.values()]
        )
    except UnicodeEncodeError as exc:
        raise ValueError("Alignment contains non-ASCII characters.") from exc

    columns = np.ascontiguousarray(raw.T)  # (sites x taxa)
    unique, first, counts = np.unique(columns, axis=0, return_index=True, return_counts=True)
    order = np.argsort(first, kind="stable")
    symbols = np.ascontiguousarray(unique[order].T)  # (taxa x patterns)
    weights = counts[order].astype(np.int64)

    n_taxa, n_patterns = symbols.shape
    leaf_costs = np.full((n_taxa, n_patterns, len(states)), np.inf)
    leaf_masks = np.zeros((n_taxa, n_patterns), dtype=np.uint32)
    for code in np.unique(symbols):
        allowed = allowed_states(chr(code), states)
        row = np.array([0.0 if state in allowed else np.inf for state in states])
        mask = sum(1 << i for i, state in enumerate(states) if state in allowed)
        where = symbols == code
        leaf_costs[where] = row
        leaf_masks[where] = mask

    for array in (symbols, weights, leaf_costs, leaf_masks):
        array.setflags(write=False)
    return PatternMatrix(alignment.taxa, states, symbols, weights, leaf_costs, leaf_masks)


def compress_patterns(alignment: Alignment) -> tuple[SitePattern, ...]:
    """Return unique site patterns in taxon order, retaining multiplicities.

    Thin wrapper around :func:`pattern_matrix` for code that still works on
    letter tuples; both use the same pattern order.
    """
    return pattern_matrix(alignment).site_patterns()
