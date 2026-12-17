"""Simulated annealing and great deluge: single-move proposals scored by views."""

import random
from collections import Counter

import pytest

from phylosearch.alignment import Alignment
from phylosearch.exhaustive import exhaustive_optimum
from phylosearch.metrics import robinson_foulds
from phylosearch.newick import dumps_newick, loads_newick
from phylosearch.nni import apply_move, nni_neighbourhood, random_move
from phylosearch.parsimony import DNA_COST, sankoff_score
from phylosearch.search import great_deluge, search_with_restarts, simulated_annealing
from phylosearch.simulation import simulate_alignment
from phylosearch.starting_tree import stepwise_addition
from phylosearch.views import FastNNIProvider

TS_TV = {x: {y: 0 if x == y else (1 if {x, y} in ({"A", "G"}, {"C", "T"}) else 2)
             for y in "ACGT"} for x in "ACGT"}


def simulated(n_taxa, n_sites, seed, p=0.1):
    truth = stepwise_addition(Alignment({f"t{i}": "A" for i in range(n_taxa)}), seed=seed)
    return simulate_alignment(truth, n_sites=n_sites, seed=seed, substitution_probability=p)


def test_random_move_reaches_every_neighbour_uniformly():
    tree = loads_newick("(((A,B),C),((D,E),F));")
    neighbours = nni_neighbourhood(tree)
    assert len(neighbours) == 6
    rng, counts = random.Random(0), Counter()
    for _ in range(6000):
        candidate = tree.copy()
        apply_move(candidate, random_move(candidate, rng))
        matches = [i for i, n in enumerate(neighbours) if robinson_foulds(candidate, n) == 0]
        assert len(matches) == 1
        counts[matches[0]] += 1
    assert len(counts) == 6
    assert min(counts.values()) > 850  # 1000 expected each


def test_random_move_none_without_internal_edge():
    assert random_move(loads_newick("(A,B,C);"), random.Random(0)) is None


@pytest.mark.parametrize("cost", [DNA_COST, TS_TV])
def test_single_move_scores_match_sankoff_along_a_walk(cost):
    alignment = simulated(12, 60, seed=4)
    tree = stepwise_addition(alignment, seed=1, cost_matrix=cost)
    provider = FastNNIProvider(tree.copy(), alignment, cost)
    provider.reset(tree)
    rng = random.Random(1)
    for step in range(60):
        move = random_move(tree, rng)
        expected_tree = tree.copy()
        apply_move(expected_tree, move)
        assert provider.score_move(move) == sankoff_score(expected_tree, alignment, cost)
        if step % 2 == 0:
            provider.apply(move)
            assert provider.score() == sankoff_score(tree, alignment, cost)
    tree.validate()


@pytest.mark.parametrize("algorithm", [simulated_annealing, great_deluge])
@pytest.mark.parametrize("use_views", [True, False])
def test_result_score_is_true_score_and_budget_is_respected(algorithm, use_views):
    alignment = simulated(10, 80, seed=2)
    score = lambda t: sankoff_score(t, alignment)
    start = stepwise_addition(alignment, seed=9)
    before = dumps_newick(start)
    provider = FastNNIProvider(start.copy(), alignment) if use_views else None
    result = algorithm(start, score, max_evaluations=300, seed=5, fast_provider=provider)
    result.tree.validate()
    assert dumps_newick(start) == before  # the input tree is not modified
    assert result.score == score(result.tree)
    assert result.score <= score(start)
    assert result.evaluations == 300
    assert [s for _, _, s in result.history] == sorted(
        (s for _, _, s in result.history), reverse=True)


@pytest.mark.parametrize("algorithm", [simulated_annealing, great_deluge])
def test_views_and_full_scoring_take_the_same_path(algorithm):
    alignment = simulated(9, 50, seed=3)
    score = lambda t: sankoff_score(t, alignment)
    start = stepwise_addition(alignment, seed=3)
    fast = algorithm(start, score, max_evaluations=400, seed=8,
                     fast_provider=FastNNIProvider(start.copy(), alignment))
    slow = algorithm(start, score, max_evaluations=400, seed=8)
    assert (fast.score, fast.accepted_moves) == (slow.score, slow.accepted_moves)
    assert robinson_foulds(fast.tree, slow.tree) == 0


def test_best_tree_is_kept_while_annealing_walks_uphill():
    alignment = simulated(10, 80, seed=6)
    score = lambda t: sankoff_score(t, alignment)
    start = stepwise_addition(alignment, seed=6)
    # Very hot, no cooling: almost every move is accepted, the walk ends far
    # from its best tree, which must still be returned with its own score.
    result = simulated_annealing(start, score, max_evaluations=500, seed=1,
                                 initial_temperature=1000.0, cooling_rate=1.0,
                                 fast_provider=FastNNIProvider(start.copy(), alignment))
    assert result.accepted_moves > 400
    assert result.score == score(result.tree) == result.history[-1][2]


def test_deluge_fixed_rain_rate_and_level():
    alignment = simulated(8, 40, seed=1)
    score = lambda t: sankoff_score(t, alignment)
    start = stepwise_addition(alignment, seed=1)
    # Level below the start score and no rain: nothing worse than the level is accepted.
    result = great_deluge(start, score, max_evaluations=200, seed=2,
                          water_level=score(start) - 1000, rain_rate=0.0)
    assert result.accepted_moves == 0 and result.score == score(start)


def test_deluge_greedy_phase_accepts_no_worsening():
    alignment = simulated(10, 80, seed=7)
    score = lambda t: sankoff_score(t, alignment)
    start = stepwise_addition(alignment, seed=7)
    # finish_fraction tiny: after the first evaluation the level equals the best
    # score, so the walk never gets worse than the best tree found so far.
    result = great_deluge(start, score, max_evaluations=300, seed=4, finish_fraction=0.001,
                          fast_provider=FastNNIProvider(start.copy(), alignment))
    assert result.score <= score(start)
    assert result.score == score(result.tree)


@pytest.mark.parametrize("fraction", [0.0, -0.1, 1.5])
def test_deluge_rejects_invalid_finish_fraction(fraction):
    alignment = simulated(6, 20, seed=1)
    start = stepwise_addition(alignment, seed=1)
    with pytest.raises(ValueError):
        great_deluge(start, lambda t: sankoff_score(t, alignment), max_evaluations=10,
                     finish_fraction=fraction)


@pytest.mark.parametrize("mode", ["annealing", "great-deluge"])
def test_modes_find_exhaustive_optimum_on_small_alignments(mode):
    for seed in range(3):
        alignment = simulated(7, 40, seed=seed, p=0.15)
        optimum, _ = exhaustive_optimum(alignment)
        result = search_with_restarts(alignment, mode=mode, restarts=3,
                                      max_evaluations=400, seed=seed)
        assert result.score == optimum


@pytest.mark.parametrize("mode", ["annealing", "great-deluge"])
def test_same_seed_same_result(mode):
    alignment = simulated(10, 60, seed=5)
    runs = [search_with_restarts(alignment, mode=mode, restarts=2, max_evaluations=300,
                                 seed=11) for _ in range(2)]
    assert runs[0].score == runs[1].score
    assert dumps_newick(runs[0].tree) == dumps_newick(runs[1].tree)
