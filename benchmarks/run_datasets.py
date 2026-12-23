"""Run all search modes on every dataset in benchmarks/data/.

For each dataset folder (alignment.phy + params.json, and true_tree.nwk if the
true tree is known) and each mode this runs several independent searches and
writes one CSV row per run, plus a Markdown summary with compact tables. Modes:
a single hill climbing descent (hill), hill climbing restarted from new random
start trees until the evaluation budget is used up (hill-restarts), simulated
annealing (annealing) and great deluge (great-deluge).

Example:
  PYTHONHASHSEED=0 python benchmarks/run_datasets.py --restarts 3 --evaluations 10000
  PYTHONHASHSEED=0 python benchmarks/run_datasets.py --pattern "real_*" \
    --output results/real_ours.csv
"""

from __future__ import annotations

import argparse
import csv
import json
import platform
import random
import statistics
import time
from datetime import datetime
from pathlib import Path

from phylosearch.alignment import read_phylip
from phylosearch.metrics import robinson_foulds
from phylosearch.newick import dumps_newick, read_newick
from phylosearch.parsimony import DNA_COST, sankoff_score
from phylosearch.search import SearchResult, great_deluge, hill_climbing, simulated_annealing
from phylosearch.starting_tree import stepwise_addition
from phylosearch.views import FastNNIProvider

MODES = {"hill": hill_climbing, "hill-restarts": hill_climbing,
         "annealing": simulated_annealing, "great-deluge": great_deluge}
FIELDS = ["dataset", "taxa", "sites", "mean_branch", "patterns", "mode", "restart", "seed",
          "true_tree_score", "start_score", "final_score", "improvement_over_start",
          "diff_to_true_score", "rf_to_true", "rf_normalized", "evaluations",
          "accepted_moves", "moves_per_second", "start_tree_seconds", "search_seconds",
          "total_seconds"]


def dataset_dirs(root: Path, pattern: str) -> list[Path]:
    dirs = [d for d in root.glob(pattern) if (d / "alignment.phy").is_file()]
    return sorted(dirs, key=lambda d: (json.loads((d / "params.json").read_text())["n_taxa"],
                                       d.name))


def run_restarts(alignment, seed: int, evaluations: int):
    """Hill climbing from new start trees until ``evaluations`` moves are scored.

    The first descent uses ``seed`` itself, so it equals the run of mode "hill"
    with that seed. The last descent is cut off when the budget runs out.
    Building the start trees costs no evaluations but is timed.
    """
    rng = random.Random(seed)
    best = first_score = None
    run_seed, used, accepted, start_seconds, search_seconds = seed, 0, 0, 0.0, 0.0
    while used < evaluations:
        result, start_score, seconds = run_one(alignment, "hill", run_seed, evaluations - used)
        if best is None:
            best, first_score = result, start_score
        elif result.score < best.score:
            best = result
        used += result.evaluations
        accepted += result.accepted_moves
        start_seconds += seconds
        search_seconds += result.elapsed_seconds
        run_seed = rng.randrange(2**32)
    combined = SearchResult(best.tree, best.score, used, accepted, search_seconds, [])
    return combined, first_score, start_seconds


def run_one(alignment, mode: str, seed: int, evaluations: int):
    if mode == "hill-restarts":
        return run_restarts(alignment, seed, evaluations)
    started = time.perf_counter()
    initial = stepwise_addition(alignment, seed=seed, cost_matrix=DNA_COST)
    provider = FastNNIProvider(initial.copy(), alignment, DNA_COST)
    start_seconds = time.perf_counter() - started
    start_score = sankoff_score(initial, alignment, DNA_COST)
    result = MODES[mode](initial, lambda tree: sankoff_score(tree, alignment, DNA_COST),
                         max_evaluations=evaluations, seed=seed, fast_provider=provider)
    return result, start_score, start_seconds


def summarise(rows: list[dict]) -> str:
    """Compact Markdown tables: one per question, one column per search mode."""
    modes = [m for m in MODES if any(r["mode"] == m for r in rows)]
    labels = {"hill": "Hill climbing (1 descent)",
              "hill-restarts": "Hill climbing (restarts)", "annealing": "Annealing",
              "great-deluge": "Great deluge"}
    best: dict[str, float] = {}
    for row in rows:
        best[row["dataset"]] = min(best.get(row["dataset"], float("inf")), row["final_score"])

    def select(**wanted) -> list[dict]:
        return [r for r in rows if all(r[k] == v for k, v in wanted.items())]

    def hits(runs: list[dict]) -> str:
        return f"{sum(r['final_score'] == best[r['dataset']] for r in runs)}/{len(runs)}"

    def extra(runs: list[dict]) -> float:
        return statistics.mean(r["final_score"] - best[r["dataset"]] for r in runs)

    def table(left: list[str], body: list[list[str]]) -> str:
        head = left + [labels[m] for m in modes]
        return "\n".join("| " + " | ".join(line) + " |"
                         for line in [head, ["---"] * len(head), *body])

    real = any(r["mean_branch"] is None for r in rows)  # no simulation settings to group by
    groups = [] if real else sorted({(r["taxa"], r["mean_branch"]) for r in rows})
    names = sorted(best, key=lambda d: (select(dataset=d)[0]["taxa"], d))

    def overview(cell) -> str:
        if real:
            return table(["Dataset"], [
                [name] + [cell(c) if c else "-" for c in
                          (select(dataset=name, mode=m) for m in modes)] for name in names])
        body = []
        for taxa, branch in groups:
            cells = [select(taxa=taxa, mean_branch=branch, mode=m) for m in modes]
            body.append([f"{taxa:.0f}", f"{branch:g}"] + [cell(c) if c else "-" for c in cells])
        return table(["Taxa", "Branch"], body)

    detail = []
    for name in names:
        first = select(dataset=name)[0]
        cells = [select(dataset=name, mode=m) for m in modes]
        left = [name, f"{best[name]:.0f}"] if real else [
            f"{first['taxa']:.0f}", f"{first['mean_branch']:g}", name.rsplit("_seed", 1)[-1],
            f"{best[name]:.0f}", f"{first['true_tree_score']:.0f}"]
        detail.append(left
                      + [f"+{extra(c):.1f} ({hits(c)})" if c else "-" for c in cells])

    truth_section = [] if real else [
        "## How close is the tree to the true tree?\n\nMean Robinson-Foulds distance to "
        "the generating tree: number of splits present in only one of the two trees. "
        "0 means identical, the maximum is 2(n-3).",
        overview(lambda c: f"{statistics.mean(r['rf_to_true'] for r in c):.1f}")]
    return "\n\n".join([
        "## How often is the best score found?\n\nRuns that reach the best score known "
        "for their dataset (found by any mode here, not proven optimal). Higher is better.",
        overview(hits),
        "## How far off is a run on average?\n\nMean parsimony steps above that best "
        "score. 0 is best.",
        overview(lambda c: f"+{extra(c):.1f}"),
        *truth_section,
        "## How long does a run take?\n\nMean seconds per run including the start tree. "
        "A single hill climbing descent stops at its first local optimum, all other modes "
        "use the whole budget. With restarts, most of the time goes into new start trees.",
        overview(lambda c: f"{statistics.mean(r['total_seconds'] for r in c):.1f}"),
        "## Every dataset\n\nEach mode cell: mean steps above the best score (runs that "
        "reached it).",
        table(["Dataset", "Best score"] if real else
              ["Taxa", "Branch", "Seed", "Best score", "True tree score"], detail)])


def main() -> None:
    here = Path(__file__).parent
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--data", default=str(here / "data"))
    parser.add_argument("--pattern", default="sim_*", help="Glob for dataset folders")
    parser.add_argument("--modes", nargs="+", default=list(MODES), choices=list(MODES))
    parser.add_argument("--restarts", type=int, default=3,
                        help="Independent runs per dataset and mode")
    parser.add_argument("--evaluations", type=int, default=10000,
                        help="NNI evaluation budget per run")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--output", default="results/datasets_benchmark.csv")
    parser.add_argument("--append", action="store_true",
                        help="Append to an existing CSV (e.g. to run datasets in batches); "
                             "the summary is rebuilt from the whole CSV")
    args = parser.parse_args()

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    trees_dir = output.with_name(output.stem + "_trees")
    trees_dir.mkdir(exist_ok=True)
    append = args.append and output.is_file()
    with output.open("a" if append else "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        if not append:
            writer.writeheader()
        for folder in dataset_dirs(Path(args.data), args.pattern):
            params = json.loads((folder / "params.json").read_text())
            alignment = read_phylip(folder / "alignment.phy")
            truth_file = folder / "true_tree.nwk"  # real data has none; its columns stay empty
            truth = read_newick(str(truth_file)) if truth_file.is_file() else None
            true_score = sankoff_score(truth, alignment, DNA_COST) if truth else ""
            max_rf = 2 * (params["n_taxa"] - 3)
            for mode in args.modes:
                for restart in range(args.restarts):
                    seed = args.seed + restart
                    result, start_score, start_seconds = run_one(
                        alignment, mode, seed, args.evaluations)
                    rf = robinson_foulds(result.tree, truth) if truth else ""
                    total = start_seconds + result.elapsed_seconds
                    row = {
                        "dataset": folder.name, "taxa": params["n_taxa"],
                        "sites": params["n_sites"],
                        "mean_branch": params.get("mean_branch_length", ""),
                        "patterns": params["distinct_site_patterns"], "mode": mode,
                        "restart": restart, "seed": seed, "true_tree_score": true_score,
                        "start_score": start_score, "final_score": result.score,
                        "improvement_over_start": start_score - result.score,
                        "diff_to_true_score": result.score - true_score if truth else "",
                        "rf_to_true": rf,
                        "rf_normalized": round(rf / max_rf, 4) if truth else "",
                        "evaluations": result.evaluations,
                        "accepted_moves": result.accepted_moves,
                        "moves_per_second": round(result.evaluations / result.elapsed_seconds
                                                  if result.elapsed_seconds else 0.0, 1),
                        "start_tree_seconds": round(start_seconds, 4),
                        "search_seconds": round(result.elapsed_seconds, 4),
                        "total_seconds": round(total, 4),
                    }
                    writer.writerow(row)
                    handle.flush()
                    (trees_dir / f"{folder.name}_{mode}_r{restart}.nwk").write_text(
                        dumps_newick(result.tree) + "\n", encoding="utf-8")
                    versus_truth = f"(true {true_score:.0f}) RF {rf:.0f} " if truth else ""
                    print(f"{folder.name} {mode:12s} r{restart} score {result.score:.0f} "
                          f"{versus_truth}evals {result.evaluations} {total:.1f}s", flush=True)

    with output.open(newline="", encoding="utf-8") as handle:
        rows = [{key: (value if key in ("dataset", "mode") else float(value) if value else None)
                 for key, value in row.items()} for row in csv.DictReader(handle)]
    summary = output.with_suffix(".md")
    summary.write_text(
        f"# Benchmark of our search modes\n\n"
        f"Run {datetime.now():%Y-%m-%d %H:%M}, {platform.processor() or platform.machine()}, "
        f"Python {platform.python_version()}. Start tree: random-order stepwise addition; "
        f"{args.restarts} independent runs per mode (seeds {args.seed}.."
        f"{args.seed + args.restarts - 1}), budget {args.evaluations} NNI evaluations per run. "
        f"All single runs with every measured value are in `{output.name}`.\n\n"
        + summarise(rows) + "\n", encoding="utf-8")
    print(f"Wrote {output}, {summary} and {trees_dir}/")


if __name__ == "__main__":
    main()
