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

ScoreFunction = Callable[[Tree], float]


@dataclass
class SearchResult:
    tree: Tree
    score: float
    evaluations: int
    accepted_moves: int
    elapsed_seconds: float
    history: list[tuple[float, float]]


def _score_function(alignment: Alignment, cost_matrix) -> ScoreFunction:
    return lambda tree: sankoff_score(tree, alignment, cost_matrix)


def hill_climbing(initial_tree: Tree, score: ScoreFunction, *, max_evaluations: int = 10000,
                  first_improvement: bool = False, seed: int | None = None) -> SearchResult:
    rng = random.Random(seed)
    current = initial_tree.copy()
    current_score = score(current)
    best = current.copy()
    best_score = current_score
    evaluations = accepted = 0
    history = [(0.0, best_score)]
    start = time.perf_counter()
    while evaluations < max_evaluations:
        candidates = list(nni_neighbours(current))
        rng.shuffle(candidates)
        chosen = None
        best_candidate_score = current_score
        for _, candidate in candidates:
            candidate_score = score(candidate)
            evaluations += 1
            if candidate_score < best_candidate_score:
                chosen, best_candidate_score = candidate, candidate_score
                if first_improvement:
                    break
            if evaluations >= max_evaluations:
                break
        if chosen is None:
            break
        current, current_score = chosen, best_candidate_score
        accepted += 1
        if current_score < best_score:
            best, best_score = current.copy(), current_score
        history.append((time.perf_counter() - start, best_score))
    return SearchResult(best, best_score, evaluations, accepted,
                        time.perf_counter() - start, history)


def simulated_annealing(initial_tree: Tree, score: ScoreFunction, *,
                        max_evaluations: int = 10000, initial_temperature: float = 5.0,
                        cooling_rate: float = 0.995, seed: int | None = None) -> SearchResult:
    if initial_temperature <= 0 or not 0 < cooling_rate < 1:
        raise ValueError("Temperature must be positive and cooling_rate must be in (0, 1).")
    rng = random.Random(seed)
    current = initial_tree.copy()
    current_score = score(current)
    best, best_score = current.copy(), current_score
    temperature = initial_temperature
    evaluations = accepted = 0
    history = [(0.0, best_score)]
    start = time.perf_counter()
    while evaluations < max_evaluations:
        candidates = list(nni_neighbours(current))
        if not candidates:
            break
        _, candidate = rng.choice(candidates)
        candidate_score = score(candidate)
        evaluations += 1
        delta = candidate_score - current_score
        if delta <= 0 or rng.random() < math.exp(-delta / max(temperature, 1e-12)):
            current, current_score = candidate, candidate_score
            accepted += 1
            if current_score < best_score:
                best, best_score = current.copy(), current_score
                history.append((time.perf_counter() - start, best_score))
        temperature *= cooling_rate
    return SearchResult(best, best_score, evaluations, accepted,
                        time.perf_counter() - start, history)


def great_deluge(initial_tree: Tree, score: ScoreFunction, *,
                 max_evaluations: int = 10000, water_level: float | None = None,
                 rain_rate: float = 0.01, seed: int | None = None) -> SearchResult:
    if rain_rate < 0:
        raise ValueError("rain_rate must be non-negative.")
    rng = random.Random(seed)
    current = initial_tree.copy()
    current_score = score(current)
    best, best_score = current.copy(), current_score
    level = float(water_level) if water_level is not None else current_score + max(1.0, current_score * 0.1)
    evaluations = accepted = 0
    history = [(0.0, best_score)]
    start = time.perf_counter()
    while evaluations < max_evaluations:
        candidates = list(nni_neighbours(current))
        if not candidates:
            break
        _, candidate = rng.choice(candidates)
        candidate_score = score(candidate)
        evaluations += 1
        if candidate_score <= level:
            current, current_score = candidate, candidate_score
            accepted += 1
            if current_score < best_score:
                best, best_score = current.copy(), current_score
                history.append((time.perf_counter() - start, best_score))
        level -= rain_rate
    return SearchResult(best, best_score, evaluations, accepted,
                        time.perf_counter() - start, history)


def search_with_restarts(alignment: Alignment, *, mode: str = "hill",
                         restarts: int = 5, max_evaluations: int = 10000,
                         seed: int | None = None, cost_matrix=DNA_COST,
                         start_method: str = "stepwise", **kwargs) -> SearchResult:
    """Run a selected search mode from independently seeded starting trees."""
    from .starting_tree import neighbour_joining, stepwise_addition

    if restarts < 1:
        raise ValueError("restarts must be at least one.")
    rng = random.Random(seed)
    score = _score_function(alignment, cost_matrix)
    algorithms = {
        "hill": hill_climbing,
        "annealing": simulated_annealing,
        "great-deluge": great_deluge,
    }
    if mode not in algorithms:
        raise ValueError(f"Unknown search mode {mode!r}; choose {', '.join(algorithms)}.")
    if start_method not in {"stepwise", "nj"}:
        raise ValueError("start_method must be 'stepwise' or 'nj'.")
    best_result = None
    for _ in range(restarts):
        run_seed = rng.randrange(2**32)
        initial = (stepwise_addition(alignment, seed=run_seed, cost_matrix=cost_matrix)
                   if start_method == "stepwise" else neighbour_joining(alignment))
        result = algorithms[mode](initial, score, max_evaluations=max_evaluations,
                                  seed=run_seed, **kwargs)
        if best_result is None or result.score < best_result.score:
            best_result = result
    assert best_result is not None
    return best_result
