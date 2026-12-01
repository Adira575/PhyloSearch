"""NNI-based hill climbing, simulated annealing, great deluge and restarts."""

from __future__ import annotations

import math
import random
import time
from dataclasses import dataclass
from typing import Callable

from .alignment import Alignment
from .nni import nni_neighbours
from .parsimony import DNA_COST, sankoff_score
from .tree import Tree
from .views import FastNNIProvider

ScoreFunction = Callable[[Tree], float]
NeighbourProvider = Callable[[Tree], list[tuple[Tree, float]]]


@dataclass
class SearchResult:
    tree: Tree
    score: float
    evaluations: int
    accepted_moves: int
    elapsed_seconds: float
    history: list[tuple[float, int, float]]


def _candidate_list(tree: Tree, score: ScoreFunction,
                    fast_provider: NeighbourProvider | None):
    if fast_provider is not None:
        return fast_provider(tree)
    return [(candidate, score(candidate)) for _, candidate in nni_neighbours(tree)]


def hill_climbing(initial_tree: Tree, score: ScoreFunction, *, max_evaluations: int = 10000,
                  first_improvement: bool = False, seed: int | None = None,
                  fast_provider: NeighbourProvider | None = None) -> SearchResult:
    start = time.perf_counter()
    rng = random.Random(seed)
    current, current_score = initial_tree.copy(), score(initial_tree)
    best, best_score = current.copy(), current_score
    evaluations = accepted = 0
    history = [(time.perf_counter() - start, 0, best_score)]
    while evaluations < max_evaluations:
        candidates = _candidate_list(current, score, fast_provider)
        evaluations += len(candidates)
        rng.shuffle(candidates)
        chosen, chosen_score = None, current_score
        for candidate, candidate_score in candidates:
            if candidate_score < chosen_score:
                chosen, chosen_score = candidate, candidate_score
                if first_improvement:
                    break
        if chosen is None:
            break
        current, current_score = chosen, chosen_score
        accepted += 1
        if current_score < best_score:
            best, best_score = current.copy(), current_score
        history.append((time.perf_counter() - start, evaluations, best_score))
    return SearchResult(best, best_score, evaluations, accepted,
                        time.perf_counter() - start, history)


def simulated_annealing(initial_tree: Tree, score: ScoreFunction, *,
                        max_evaluations: int = 10000, initial_temperature: float = 5.0,
                        cooling_rate: float = 0.995, seed: int | None = None,
                        fast_provider: NeighbourProvider | None = None) -> SearchResult:
    if initial_temperature <= 0 or not 0 < cooling_rate < 1:
        raise ValueError("Temperature must be positive and cooling_rate must be in (0, 1).")
    start = time.perf_counter()
    rng = random.Random(seed)
    current, current_score = initial_tree.copy(), score(initial_tree)
    best, best_score = current.copy(), current_score
    temperature = initial_temperature
    evaluations = accepted = 0
    history = [(time.perf_counter() - start, 0, best_score)]
    while evaluations < max_evaluations:
        candidates = _candidate_list(current, score, fast_provider)
        if not candidates:
            break
        evaluations += len(candidates)
        candidate, candidate_score = rng.choice(candidates)
        delta = candidate_score - current_score
        if delta <= 0 or rng.random() < math.exp(-delta / max(temperature, 1e-12)):
            current, current_score = candidate, candidate_score
            accepted += 1
            if current_score < best_score:
                best, best_score = current.copy(), current_score
                history.append((time.perf_counter() - start, evaluations, best_score))
        temperature *= cooling_rate
    return SearchResult(best, best_score, evaluations, accepted,
                        time.perf_counter() - start, history)


def great_deluge(initial_tree: Tree, score: ScoreFunction, *,
                 max_evaluations: int = 10000, water_level: float | None = None,
                 rain_rate: float = 0.01, seed: int | None = None,
                 fast_provider: NeighbourProvider | None = None) -> SearchResult:
    if rain_rate < 0:
        raise ValueError("rain_rate must be non-negative.")
    start = time.perf_counter()
    rng = random.Random(seed)
    current, current_score = initial_tree.copy(), score(initial_tree)
    best, best_score = current.copy(), current_score
    level = float(water_level) if water_level is not None else current_score + max(1.0, current_score * 0.1)
    evaluations = accepted = 0
    history = [(time.perf_counter() - start, 0, best_score)]
    while evaluations < max_evaluations:
        candidates = _candidate_list(current, score, fast_provider)
        if not candidates:
            break
        evaluations += len(candidates)
        candidate, candidate_score = rng.choice(candidates)
        if candidate_score <= level:
            current, current_score = candidate, candidate_score
            accepted += 1
            if current_score < best_score:
                best, best_score = current.copy(), current_score
                history.append((time.perf_counter() - start, evaluations, best_score))
        level -= rain_rate
    return SearchResult(best, best_score, evaluations, accepted,
                        time.perf_counter() - start, history)


def search_with_restarts(alignment: Alignment, *, mode: str = "hill",
                         restarts: int = 5, max_evaluations: int = 10000,
                         seed: int | None = None, cost_matrix=DNA_COST,
                         start_method: str = "stepwise", use_views: bool = True,
                         **kwargs) -> SearchResult:
    """Run a search mode from independently seeded starts and return the best run."""
    from .starting_tree import neighbour_joining, stepwise_addition

    if restarts < 1:
        raise ValueError("restarts must be at least one.")
    rng = random.Random(seed)
    score = lambda tree: sankoff_score(tree, alignment, cost_matrix)
    algorithms = {"hill": hill_climbing, "annealing": simulated_annealing,
                  "great-deluge": great_deluge}
    if mode not in algorithms:
        raise ValueError(f"Unknown search mode {mode!r}; choose {', '.join(algorithms)}.")
    if start_method not in {"stepwise", "nj"}:
        raise ValueError("start_method must be 'stepwise' or 'nj'.")
    best_result = None
    total_evaluations = total_accepted = 0
    total_elapsed = 0.0
    combined_history = []
    overall_start = time.perf_counter()
    for _ in range(restarts):
        run_started = time.perf_counter()
        run_seed = rng.randrange(2**32)
        initial = (stepwise_addition(alignment, seed=run_seed, cost_matrix=cost_matrix)
                   if start_method == "stepwise" else neighbour_joining(alignment))
        provider = FastNNIProvider(initial.copy(), alignment, cost_matrix) if use_views else None
        setup_elapsed = time.perf_counter() - run_started
        result = algorithms[mode](initial, score, max_evaluations=max_evaluations,
                                  seed=run_seed, fast_provider=provider, **kwargs)
        combined_history.extend((t + total_elapsed + setup_elapsed, e + total_evaluations, s)
                               for t, e, s in result.history)
        total_evaluations += result.evaluations
        total_accepted += result.accepted_moves
        total_elapsed += setup_elapsed + result.elapsed_seconds
        if best_result is None or result.score < best_result.score:
            best_result = result
    assert best_result is not None
    return SearchResult(best_result.tree, best_result.score, total_evaluations,
                        total_accepted, time.perf_counter() - overall_start, combined_history)
