"""Run all three search modes on every dataset in benchmarks/data/.

For each dataset folder (alignment.phy + true_tree.nwk + params.json) and each
mode (hill climbing, simulated annealing, great deluge) this runs several
independent single-start searches and writes one CSV row per run, plus a
Markdown summary with one row per dataset and mode.

Example:
  PYTHONHASHSEED=0 python benchmarks/run_datasets.py --restarts 3 --evaluations 10000
"""

from __future__ import annotations

import argparse
import csv
import json
import platform
import statistics
import time
from datetime import datetime
from pathlib import Path

from phylosearch.alignment import read_phylip
from phylosearch.metrics import robinson_foulds
from phylosearch.newick import dumps_newick, read_newick
from phylosearch.parsimony import DNA_COST, sankoff_score
from phylosearch.search import great_deluge, hill_climbing, simulated_annealing
from phylosearch.starting_tree import stepwise_addition
from phylosearch.views import FastNNIProvider

MODES = {"hill": hill_climbing, "annealing": simulated_annealing,
         "great-deluge": great_deluge}
FIELDS = ["dataset", "taxa", "sites", "mean_branch", "patterns", "mode", "restart", "seed",
          "true_tree_score", "start_score", "final_score", "improvement_over_start",
          "diff_to_true_score", "rf_to_true", "rf_normalized", "evaluations",
          "accepted_moves", "moves_per_second", "start_tree_seconds", "search_seconds",
          "total_seconds"]


def dataset_dirs(root: Path, pattern: str) -> list[Path]:
    dirs = [d for d in root.glob(pattern) if (d / "alignment.phy").is_file()]
    return sorted(dirs, key=lambda d: (json.loads((d / "params.json").read_text())["n_taxa"],
                                       d.name))


def run_one(alignment, mode: str, seed: int, evaluations: int):
    started = time.perf_counter()
    initial = stepwise_addition(alignment, seed=seed, cost_matrix=DNA_COST)
    provider = FastNNIProvider(initial.copy(), alignment, DNA_COST)
    start_seconds = time.perf_counter() - started
    start_score = sankoff_score(initial, alignment, DNA_COST)
    result = MODES[mode](initial, lambda tree: sankoff_score(tree, alignment, DNA_COST),
                         max_evaluations=evaluations, seed=seed, fast_provider=provider)
    return result, start_score, start_seconds


def summarise(rows: list[dict]) -> str:
    lines = ["| Dataset | Mode | Best score | Mean score | True-tree score | Runs at best | "
             "Min RF | Mean RF | Mean evals | Mean moves/s | Mean time (s) |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    best_overall = {}
    for row in rows:
        key = row["dataset"]
        best_overall[key] = min(best_overall.get(key, float("inf")), row["final_score"])
    groups: dict[tuple[str, str], list[dict]] = {}
    for row in rows:
        groups.setdefault((row["dataset"], row["mode"]), []).append(row)
    for (dataset, mode), runs in groups.items():
        scores = [r["final_score"] for r in runs]
        rfs = [r["rf_to_true"] for r in runs]
        at_best = sum(s == best_overall[dataset] for s in scores)
        lines.append(
            f"| {dataset} | {mode} | {min(scores):.0f} | {statistics.mean(scores):.1f} | "
            f"{runs[0]['true_tree_score']:.0f} | {at_best}/{len(runs)} | {min(rfs):.0f} | "
            f"{statistics.mean(rfs):.1f} | {statistics.mean(r['evaluations'] for r in runs):.0f} | "
            f"{statistics.mean(r['moves_per_second'] for r in runs):.0f} | "
            f"{statistics.mean(r['total_seconds'] for r in runs):.2f} |")
    return "\n".join(lines)


def main() -> None:
    here = Path(__file__).parent
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--data", default=str(here / "data"))
    parser.add_argument("--pattern", default="sim_*", help="Glob for dataset folders")
    parser.add_argument("--modes", nargs="+", default=list(MODES), choices=list(MODES))
    parser.add_argument("--restarts", type=int, default=3,
                        help="Independent single-start runs per dataset and mode")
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
            truth = read_newick(str(folder / "true_tree.nwk"))
            true_score = sankoff_score(truth, alignment, DNA_COST)
            max_rf = 2 * (params["n_taxa"] - 3)
            for mode in args.modes:
                for restart in range(args.restarts):
                    seed = args.seed + restart
                    result, start_score, start_seconds = run_one(
                        alignment, mode, seed, args.evaluations)
                    rf = robinson_foulds(result.tree, truth)
                    total = start_seconds + result.elapsed_seconds
                    row = {
                        "dataset": folder.name, "taxa": params["n_taxa"],
                        "sites": params["n_sites"], "mean_branch": params["mean_branch_length"],
                        "patterns": params["distinct_site_patterns"], "mode": mode,
                        "restart": restart, "seed": seed, "true_tree_score": true_score,
                        "start_score": start_score, "final_score": result.score,
                        "improvement_over_start": start_score - result.score,
                        "diff_to_true_score": result.score - true_score,
                        "rf_to_true": rf, "rf_normalized": round(rf / max_rf, 4),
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
                    print(f"{folder.name} {mode:12s} r{restart} score {result.score:.0f} "
                          f"(true {true_score:.0f}) RF {rf:.0f} evals {result.evaluations} "
                          f"{total:.1f}s", flush=True)

    with output.open(newline="", encoding="utf-8") as handle:
        rows = [{key: (value if key in ("dataset", "mode") else float(value))
                 for key, value in row.items()} for row in csv.DictReader(handle)]
    summary = output.with_suffix(".md")
    summary.write_text(
        f"# Benchmark on simulated datasets\n\n"
        f"Run {datetime.now():%Y-%m-%d %H:%M}, {platform.processor() or platform.machine()}, "
        f"Python {platform.python_version()}. Start tree: random-order stepwise addition; "
        f"{args.restarts} independent runs per mode (seeds {args.seed}.."
        f"{args.seed + args.restarts - 1}), budget {args.evaluations} NNI evaluations per run.\n"
        f"'Runs at best' counts runs reaching the best score found by any mode on that "
        f"dataset. RF is the raw Robinson-Foulds count to the generating tree.\n\n"
        + summarise(rows) + "\n", encoding="utf-8")
    print(f"Wrote {output}, {summary} and {trees_dir}/")


if __name__ == "__main__":
    main()
