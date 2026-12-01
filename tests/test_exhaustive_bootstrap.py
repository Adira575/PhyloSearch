from phylosearch.alignment import read_fasta
from phylosearch.bootstrap import parsimony_bootstrap
from phylosearch.exhaustive import all_unrooted_binary_trees, exhaustive_optimum
from phylosearch.parsimony import fitch_score, sankoff_score
from phylosearch.newick import loads_newick


def test_exhaustive_topology_counts():
    assert len(list(all_unrooted_binary_trees(["A", "B", "C", "D"]))) == 3
    assert len(list(all_unrooted_binary_trees(["A", "B", "C", "D", "E"]))) == 15
    assert len(list(all_unrooted_binary_trees(["A", "B", "C", "D", "E", "F"]))) == 105
    assert len(list(all_unrooted_binary_trees(list("ABCDEFGH")))) == 10395


def test_exhaustive_optimum_matches_known_four_taxon_score():
    alignment = read_fasta(">A\nAAG\n>B\nAAT\n>C\nGAT\n>D\nGGT\n")
    score, tree = exhaustive_optimum(alignment)
    assert score == 3
    assert fitch_score(tree, alignment) == 3


def test_sankoff_uses_custom_cost_matrix():
    alignment = read_fasta(">A\n0\n>B\n0\n>C\n1\n>D\n1\n")
    tree = loads_newick("((A,B),(C,D));")
    cost = {"0": {"0": 0, "1": 2}, "1": {"0": 2, "1": 0}}
    assert sankoff_score(tree, alignment, cost) == 2


def test_parsimony_bootstrap_produces_bounded_support():
    alignment = read_fasta(">A\nAACCGG\n>B\nAACCGT\n>C\nGGCCGT\n>D\nGGTTGT\n>E\nAGTTAT\n")
    result = parsimony_bootstrap(alignment, replicates=2, restarts=1,
                                 max_evaluations=20, seed=3)
    assert len(result.replicate_trees) == 2
    assert all(0 <= value <= 100 for value in result.split_support.values())


def test_asymmetric_cost_matrix_is_rejected_for_unrooted_tree():
    import pytest
    alignment = read_fasta(">A\n0\n>B\n0\n>C\n1\n>D\n1\n")
    tree = loads_newick("((A,B),(C,D));")
    asymmetric = {"0": {"0": 0, "1": 1}, "1": {"0": 2, "1": 0}}
    with pytest.raises(ValueError, match="symmetric"):
        sankoff_score(tree, alignment, asymmetric)
