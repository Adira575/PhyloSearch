"""Preparing published alignments as benchmark datasets."""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent.parent / "benchmarks"))

from make_real_dataset import clean, statistics  # noqa: E402

from phylosearch.alignment import read_phylip  # noqa: E402


def test_clean_renames_and_leaves_out_identical_taxa():
    kept, dropped = clean(read_phylip("4 4\nHomo_sp. ACGU\nPan ACGT\nMus A-GN\n9lives AAGT\n"))
    assert kept == {"Homo_sp_": "ACGT", "Mus": "A-GN", "t9lives": "AAGT"}
    assert dropped == {"Pan": "Homo_sp_"}


def test_clean_rejects_names_that_collide():
    with pytest.raises(SystemExit):
        clean(read_phylip("2 2\na.b AC\na-b AG\n"))


def test_statistics():
    # Columns: constant, singleton, informative, with a gap, repeated constant.
    result = statistics({"a": "AAAAA", "b": "AAA-A", "c": "AACAA", "d": "ACCAA"})
    assert result["variable_sites"] == 2
    assert result["parsimony_informative_sites"] == 1
    assert result["distinct_site_patterns"] == 4
    assert result["gap_missing_or_ambiguous_fraction"] == 0.05
