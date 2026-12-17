"""NNI-based hill climbing, simulated annealing, great deluge and restarts."""

from __future__ import annotations

import math
import random
import time
from dataclasses import dataclass
from typing import Callable

from .alignment import Alignment
from .nni import NNIMove, all_moves, apply_move, internal_nodes, random_move, undo_move
from .parsimony import DNA_COST, sankoff_score
from .tree import Tree
from .views import FastNNIProvider

ScoreFunction = Callable[[Tree], float]


@dataclass
class SearchResult:
    tree: Tree
    score: float
    evaluations: int
    accepted_moves: int
    elapsed_seconds: float
    history: list[tuple[float, int, float]]


def hill_climbing(initial_tree: Tree, score: ScoreFunction, *, max_evaluations: int = 10000,
                  first_improvement: bool = False, seed: int | None = None,
                  fast_provider: FastNNIProvider | None = None) -> SearchResult:
    """Hill climbing over the NNI neighbourhood.

    Each step scores the moves of the current tree in random order without
    applying them and applies the best improving move (ties broken at random)
    or, with ``first_improvement``, the first improving one, which ends the
    scan early. The tree is changed in place; nothing is copied. Stops at a
    local optimum or when ``max_evaluations`` moves have been scored (the last
    scan can then be cut short; the best improvement found so far is taken).
    """
    start = time.perf_counter()
    rng = random.Random(seed)
    moves, current_score = _single_move_state(initial_tree, score, fast_provider)
    evaluations = accepted = 0
    history = [(time.perf_counter() - start, 0, current_score)]
    while evaluations < max_evaluations:
        candidates = moves.all_moves()
        rng.shuffle(candidates)
        chosen, chosen_score = None, current_score
        for move in candidates:
            if evaluations >= max_evaluations:
                break
            candidate_score = moves.score_move(move)
            evaluations += 1
            if candidate_score < chosen_score:
                chosen, chosen_score = move, candidate_score
                if first_improvement:
                    break
        if chosen is None:
            break
        moves.apply(chosen)
        current_score = chosen_score
        accepted += 1
        history.append((time.perf_counter() - start, evaluations, current_score))
    return SearchResult(moves.tree.copy(), current_score, evaluations, accepted,
                        time.perf_counter() - start, history)


class _FullScoreMoves:
    """Move interface for the baseline without views: score a move by
    applying it in place, rescoring the whole tree and undoing it."""

    def __init__(self, tree: Tree, score: ScoreFunction):
        self.tree, self._score = tree, score
        self._nodes = internal_nodes(tree)

    def score(self) -> float:
        return self._score(self.tree)

    def all_moves(self) -> list[NNIMove]:
        return all_moves(self.tree, self._nodes)

    def random_move(self, rng: random.Random) -> NNIMove | None:
        return random_move(self.tree, rng, self._nodes)

    def score_move(self, move: NNIMove) -> float:
        apply_move(self.tree, move, validate=False)
        try:
            return self._score(self.tree)
        finally:
            undo_move(self.tree, move, validate=False)

    def apply(self, move: NNIMove) -> None:
        apply_move(self.tree, move, validate=False)


def _single_move_state(initial_tree: Tree, score: ScoreFunction,
                       fast_provider: FastNNIProvider | None):
    """Return the object that proposes/scores/applies moves on a private copy
    of ``initial_tree``, and the score of that tree."""
    tree = initial_tree.copy()
    if isinstance(fast_provider, FastNNIProvider):
        fast_provider.reset(tree)
        moves = fast_provider
    else:
        moves = _FullScoreMoves(tree, score)
    return moves, moves.score()


def _sample_worsening(moves, current_score: float, rng: random.Random,
                      samples: int) -> tuple[list[float], int]:
    """Score ``samples`` random moves of the start tree (none is applied) and
    return the positive score differences and the number of evaluations."""
    deltas, evaluations = [], 0
    for _ in range(samples):
        move = moves.random_move(rng)
        if move is None:
            break
        evaluations += 1
        delta = moves.score_move(move) - current_score
        if delta > 0:
            deltas.append(delta)
    return deltas, evaluations


def _calibration_samples(max_evaluations: int) -> int:
    return min(200, max(1, max_evaluations // 20))


class _BestTracker:
    """Keeps the best tree seen. The current tree is copied lazily, only when
    the search is about to move away from it, so long downhill runs cost no
    copies (each new best would otherwise be an O(n) copy)."""

    def __init__(self, tree: Tree, score: float, start: float):
        self.tree, self.score, self.start = tree, score, start
        self.current_is_best = True
        self.best_tree: Tree | None = None
        self.history = [(time.perf_counter() - start, 0, score)]

    def before_move(self, new_score: float) -> None:
        """Call before an accepted move is applied to the current tree."""
        if self.current_is_best and new_score >= self.score:
            self.best_tree = self.tree.copy()
            self.current_is_best = False

    def after_move(self, new_score: float, evaluations: int) -> None:
        if new_score < self.score:
            self.score = new_score
            self.current_is_best = True
            self.history.append((time.perf_counter() - self.start, evaluations, new_score))

    def result(self) -> Tree:
        return self.tree.copy() if self.current_is_best else self.best_tree


def simulated_annealing(initial_tree: Tree, score: ScoreFunction, *,
                        max_evaluations: int = 10000,
                        initial_temperature: float | None = None,
                        cooling_rate: float | None = None,
                        initial_acceptance: float = 0.2,
                        final_acceptance: float = 0.001,
                        seed: int | None = None,
                        fast_provider: FastNNIProvider | None = None) -> SearchResult:
    """Simulated annealing over single random NNI moves.

    Each step draws one random NNI move, scores only that move and applies it
    if delta <= 0, or with probability exp(-delta / T) if it is worse. One step
    is one evaluation. T is multiplied by ``cooling_rate`` after every step.

    Defaults (``None``) are calibrated on the start tree from a sample of random
    moves (counted as evaluations): T0 is set so that the mean worsening is
    accepted with probability ``initial_acceptance``; the cooling rate is set so
    that at the end of the budget the smallest sampled worsening is accepted
    with probability ``final_acceptance``. This makes the schedule independent
    of the score scale (number of sites, cost matrix).
    """
    if initial_temperature is not None and initial_temperature <= 0:
        raise ValueError("initial_temperature must be positive.")
    if cooling_rate is not None and not 0 < cooling_rate <= 1:
        raise ValueError("cooling_rate must be in (0, 1].")
    if not 0 < final_acceptance < initial_acceptance < 1:
        raise ValueError("Need 0 < final_acceptance < initial_acceptance < 1.")
    start = time.perf_counter()
    rng = random.Random(seed)
    moves, current_score = _single_move_state(initial_tree, score, fast_provider)
    best = _BestTracker(moves.tree, current_score, start)
    evaluations = accepted = 0
    if initial_temperature is None or cooling_rate is None:
        deltas, evaluations = _sample_worsening(
            moves, current_score, rng, _calibration_samples(max_evaluations))
        mean_delta = sum(deltas) / len(deltas) if deltas else 1.0
        min_delta = min(deltas) if deltas else 1.0
        if initial_temperature is None:
            initial_temperature = mean_delta / math.log(1 / initial_acceptance)
        if cooling_rate is None:
            final_temperature = min(min_delta / math.log(1 / final_acceptance),
                                    initial_temperature)
            steps = max(1, max_evaluations - evaluations)
            cooling_rate = (final_temperature / initial_temperature) ** (1 / steps)
    temperature = initial_temperature
    while evaluations < max_evaluations:
        move = moves.random_move(rng)
        if move is None:
            break
        candidate_score = moves.score_move(move)
        evaluations += 1
        delta = candidate_score - current_score
        if delta <= 0 or rng.random() < math.exp(-delta / max(temperature, 1e-300)):
            best.before_move(candidate_score)
            moves.apply(move)
            current_score = candidate_score
            accepted += 1
            best.after_move(current_score, evaluations)
        temperature *= cooling_rate
    return SearchResult(best.result(), best.score, evaluations, accepted,
                        time.perf_counter() - start, best.history)


def great_deluge(initial_tree: Tree, score: ScoreFunction, *,
                 max_evaluations: int = 10000, water_level: float | None = None,
                 rain_rate: float | None = None, finish_fraction: float = 0.7,
                 seed: int | None = None,
                 fast_provider: FastNNIProvider | None = None) -> SearchResult:
    """Great deluge over single random NNI moves.

    Each step draws one random NNI move, scores only that move and applies it
    if its score is <= the water level. One step is one evaluation; after
    every step the level is lowered.

    ``water_level`` (initial level) defaults to the start score plus the
    smallest worsening in a sample of random moves (counted as evaluations).
    ``rain_rate`` is a fixed decrease per evaluation if given. By default the
    level is lowered by (level - best) / evaluations left until
    ``finish_fraction * max_evaluations``, i.e. steadily towards the best score
    found, which it reaches at that point; for the rest of the budget the level
    equals the best score, so only moves that are not worse than the best tree
    are accepted (a greedy phase that can still cross score plateaus). This
    adapts to the score scale and to how much the search has improved.
    A low start level and a final greedy phase gave clearly better and more
    stable scores than the mean worsening and finishing at the very end
    (benchmark on 50/100-taxon simulated data, 10,000 evaluations).
    """
    if rain_rate is not None and rain_rate < 0:
        raise ValueError("rain_rate must be non-negative.")
    if not 0 < finish_fraction <= 1:
        raise ValueError("finish_fraction must be in (0, 1].")
    start = time.perf_counter()
    rng = random.Random(seed)
    moves, current_score = _single_move_state(initial_tree, score, fast_provider)
    best = _BestTracker(moves.tree, current_score, start)
    evaluations = accepted = 0
    if water_level is None:
        deltas, evaluations = _sample_worsening(
            moves, current_score, rng, _calibration_samples(max_evaluations))
        water_level = current_score + (min(deltas) if deltas else 1.0)
    level = float(water_level)
    finish = max(1, int(finish_fraction * max_evaluations))
    while evaluations < max_evaluations:
        move = moves.random_move(rng)
        if move is None:
            break
        candidate_score = moves.score_move(move)
        evaluations += 1
        if candidate_score <= level:
            best.before_move(candidate_score)
            moves.apply(move)
            current_score = candidate_score
            accepted += 1
            best.after_move(current_score, evaluations)
        if rain_rate is not None:
            level -= rain_rate
        else:
            remaining = finish - evaluations
            if remaining <= 0:
                level = best.score
            elif level > best.score:
                level -= (level - best.score) / remaining
    return SearchResult(best.result(), best.score, evaluations, accepted,
                        time.perf_counter() - start, best.history)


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
