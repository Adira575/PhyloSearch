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


def test_views_nni_scores_match_sankoff_over_accepted_moves():
    """Regression test: views-based NNI scores must equal full Sankoff scores
    for every neighbour, also after several accepted moves (cache reuse),
    with unit costs and with a transition/transversion cost matrix."""
    import random

    from phylosearch.alignment import Alignment
    from phylosearch.parsimony import DNA_COST
    from phylosearch.simulation import simulate_alignment

    ts_tv = {x: {y: 0 if x == y else (1 if {x, y} in ({"A", "G"}, {"C", "T"}) else 2)
                 for y in "ACGT"} for x in "ACGT"}
    for seed in range(3):
        true_tree = stepwise_addition(Alignment({f"t{i}": "A" for i in range(10)}), seed=seed)
        alignment = simulate_alignment(true_tree, n_sites=80, seed=seed,
                                       substitution_probability=0.1)
        for cost in (DNA_COST, ts_tv):
            start = stepwise_addition(alignment, seed=seed + 100, cost_matrix=cost)
            provider = FastNNIProvider(start, alignment, cost_matrix=cost)
            rng = random.Random(seed)
            for _ in range(4):
                candidates = provider(provider.tree)
                for candidate, fast_score in candidates:
                    assert fast_score == sankoff_score(candidate, alignment, cost)
                chosen, _ = rng.choice(candidates)
                provider(chosen)
                assert provider.views.score() == sankoff_score(chosen, alignment, cost)
