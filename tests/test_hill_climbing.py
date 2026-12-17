"""Hill climbing on the move interface (no candidate copies) and exhaustive checks."""

from functools import cache

import pytest

from phylosearch.alignment import Alignment
from phylosearch.exhaustive import exhaustive_optimum
from phylosearch.metrics import robinson_foulds
from phylosearch.newick import dumps_newick, loads_newick
from phylosearch.nni import all_moves, internal_edges, moves_for_edge, nni_neighbourhood
from phylosearch.parsimony import DNA_COST, sankoff_score
from phylosearch.search import hill_climbing, search_with_restarts
from phylosearch.simulation import simulate_alignment
from phylosearch.starting_tree import stepwise_addition
from phylosearch.views import FastNNIProvider

TS_TV = {x: {y: 0 if x == y else (1 if {x, y} in ({"A", "G"}, {"C", "T"}) else 2)
             for y in "ACGT"} for x in "ACGT"}


def simulated(n_taxa, n_sites, seed, p=0.15):
    truth = stepwise_addition(Alignment({f"t{i}": "A" for i in range(n_taxa)}), seed=seed)
    return simulate_alignment(truth, n_sites=n_sites, seed=seed, substitution_probability=p)


def test_all_moves_match_edge_enumeration():
    tree = loads_newick("((((A,B),C),D),((E,F),(G,H)));")
    expected = [move for u, v in internal_edges(tree) for move in moves_for_edge(tree, u, v)]
    assert all_moves(tree) == expected
    assert len(expected) == 2 * (8 - 3)


@pytest.mark.parametrize("cost", [DNA_COST, TS_TV])
@pytest.mark.parametrize("first_improvement", [False, True])
def test_hill_climbing_ends_in_local_optimum(cost, first_improvement):
    alignment = simulated(12, 80, seed=3)
    score = lambda t: sankoff_score(t, alignment, cost)
    start = stepwise_addition(alignment, seed=8, cost_matrix=cost)
    before = dumps_newick(start)
    result = hill_climbing(start, score, max_evaluations=10**6, seed=1,
                           first_improvement=first_improvement,
                           fast_provider=FastNNIProvider(start.copy(), alignment, cost))
    result.tree.validate()
    assert dumps_newick(start) == before  # the input tree is not modified
    assert result.score == score(result.tree) <= score(start)
    assert all(score(n) >= result.score for n in nni_neighbourhood(result.tree))
    scores = [s for _, _, s in result.history]
    assert scores == sorted(scores, reverse=True) and len(scores) == result.accepted_moves + 1


def test_hill_climbing_budget_is_exact():
    alignment = simulated(15, 60, seed=2, p=0.3)
    score = lambda t: sankoff_score(t, alignment)
    start = stepwise_addition(alignment, seed=2)
    result = hill_climbing(start, score, max_evaluations=30, seed=0,
                           fast_provider=FastNNIProvider(start.copy(), alignment))
    assert result.evaluations <= 30
    assert result.score == score(result.tree)


@pytest.mark.parametrize("first_improvement", [False, True])
def test_hill_views_and_full_scoring_take_the_same_path(first_improvement):
    alignment = simulated(10, 60, seed=4, p=0.25)
    score = lambda t: sankoff_score(t, alignment)
    start = stepwise_addition(alignment, seed=4)
    kwargs = {"max_evaluations": 10**6, "seed": 3, "first_improvement": first_improvement}
    fast = hill_climbing(start, score, fast_provider=FastNNIProvider(start.copy(), alignment),
                         **kwargs)
    slow = hill_climbing(start, score, **kwargs)
    assert (fast.score, fast.evaluations, fast.accepted_moves) == (
        slow.score, slow.evaluations, slow.accepted_moves)
    assert robinson_foulds(fast.tree, slow.tree) == 0


def test_best_improvement_scans_all_moves_first_improvement_stops_early():
    alignment = simulated(20, 100, seed=5, p=0.3)
    # A topology built without looking at the data, so that there is something to improve.
    start = stepwise_addition(Alignment({t: "A" for t in alignment.taxa}), seed=99)
    score = lambda t: sankoff_score(t, alignment)
    neighbourhood = 2 * (20 - 3)
    for first_improvement in (False, True):
        result = hill_climbing(start, score, max_evaluations=10**6, seed=2,
                               first_improvement=first_improvement,
                               fast_provider=FastNNIProvider(start.copy(), alignment))
        assert result.accepted_moves > 0
        evaluations = [e for _, e, _ in result.history]
        steps = [b - a for a, b in zip(evaluations, evaluations[1:])]
        if first_improvement:
            assert all(1 <= step <= neighbourhood for step in steps)
        else:
            assert all(step == neighbourhood for step in steps)
        # The last scan finds no improvement and therefore scores every move.
        assert result.evaluations - evaluations[-1] == neighbourhood


@cache
def eight_taxa_case():
    alignment = simulated(8, 60, seed=7)
    return alignment, exhaustive_optimum(alignment)[0]  # 10,395 trees, computed once


@pytest.mark.parametrize("mode", ["hill", "annealing", "great-deluge"])
def test_all_modes_find_exhaustive_optimum_with_eight_taxa(mode):
    alignment, optimum = eight_taxa_case()
    result = search_with_restarts(alignment, mode=mode, restarts=5,
                                  max_evaluations=600, seed=1)
    assert result.score == optimum
