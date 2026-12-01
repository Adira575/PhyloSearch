from phylosearch.alignment import read_fasta
from phylosearch.exhaustive import all_unrooted_binary_trees
from phylosearch.metrics import robinson_foulds
from phylosearch.newick import loads_newick
from phylosearch.nni import apply_move, nni_neighbourhood, nni_neighbours, undo_move
from phylosearch.parsimony import fitch_score, sankoff_score
from phylosearch.search import hill_climbing, search_with_restarts
from phylosearch.starting_tree import neighbour_joining, stepwise_addition
from phylosearch.views import DirectionalViews, FastNNIProvider, fast_nni_neighbours


def aln():
    return read_fasta(">A\nAACCGG\n>B\nAACCGT\n>C\nGGCCGT\n>D\nGGTTGT\n>E\nAGTTAT\n")


def test_five_taxon_nni_count_and_apply_undo():
    tree = loads_newick("(((A,B),C),(D,E));")
    assert len(nni_neighbourhood(tree)) == 4
    before = loads_newick("(((A,B),C),(D,E));")
    move, _ = next(nni_neighbours(tree))
    apply_move(tree, move)
    tree.validate()
    undo_move(tree, move)
    assert robinson_foulds(tree, before) == 0


def test_stepwise_and_nj_make_valid_trees():
    alignment = aln()
    stepwise_addition(alignment, seed=7).validate()
    neighbour_joining(alignment).validate()


def test_views_match_full_score():
    alignment = aln()
    tree = stepwise_addition(alignment, seed=5)
    assert DirectionalViews(tree, alignment).score() == sankoff_score(tree, alignment)


def test_fast_nni_scores_match_full_sankoff():
    alignment = aln()
    tree = stepwise_addition(alignment, seed=5)
    for _, candidate, fast_score in fast_nni_neighbours(tree, alignment):
        assert fast_score == sankoff_score(candidate, alignment)


def test_path_local_view_invalidation_after_accepted_move():
    alignment = aln()
    tree = stepwise_addition(alignment, seed=5)
    provider = FastNNIProvider(tree.copy(), alignment)
    candidates = provider(tree)
    candidate, _ = candidates[0]
    provider(candidate)
    assert provider.views.score() == sankoff_score(candidate, alignment)


def test_exhaustive_five_taxa_count():
    assert len(list(all_unrooted_binary_trees(["A", "B", "C", "D", "E"]))) == 15


def test_hill_climbing_returns_valid_tree():
    alignment = aln()
    tree = stepwise_addition(alignment, seed=2)
    result = hill_climbing(tree, lambda t: fitch_score(t, alignment), max_evaluations=100)
    result.tree.validate()


def test_all_three_search_modes_return_valid_trees():
    alignment = aln()
    for mode in ("hill", "annealing", "great-deluge"):
        result = search_with_restarts(alignment, mode=mode, restarts=2,
                                      max_evaluations=16, seed=13)
        result.tree.validate()
        assert result.evaluations > 0
