from phylosearch.alignment import read_fasta
from phylosearch.bootstrap import parsimony_bootstrap
from phylosearch.exhaustive import all_unrooted_binary_trees, exhaustive_optimum
from phylosearch.parsimony import fitch_score


def test_exhaustive_topology_counts():
    assert len(list(all_unrooted_binary_trees(["A", "B", "C", "D"]))) == 3
    assert len(list(all_unrooted_binary_trees(["A", "B", "C", "D", "E"]))) == 15
    assert len(list(all_unrooted_binary_trees(["A", "B", "C", "D", "E", "F"]))) == 105


def test_exhaustive_optimum_matches_known_four_taxon_score():
    alignment = read_fasta(">A\nAAG\n>B\nAAT\n>C\nGAT\n>D\nGGT\n")
    score, tree = exhaustive_optimum(alignment)
    assert score == 3
    assert fitch_score(tree, alignment) == 3


def test_parsimony_bootstrap_produces_bounded_support():
    alignment = read_fasta(">A\nAACCGG\n>B\nAACCGT\n>C\nGGCCGT\n>D\nGGTTGT\n>E\nAGTTAT\n")
    result = parsimony_bootstrap(alignment, replicates=2, restarts=1,
                                 max_evaluations=20, seed=3)
    assert len(result.replicate_trees) == 2
    assert all(0 <= value <= 100 for value in result.split_support.values())
