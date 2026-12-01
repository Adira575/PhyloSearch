"""Reproducible internal benchmark on simulated alignments with known trees."""

from __future__ import annotations

import argparse
import csv
import random
import tracemalloc
from pathlib import Path

from phylosearch.metrics import robinson_foulds
from phylosearch.search import search_with_restarts
from phylosearch.simulation import simulate_alignment
from phylosearch.tree import Tree


def random_binary_tree(taxa: list[str], seed: int) -> Tree:
    rng = random.Random(seed)
    tree = Tree()
    tree.add_node("internal_0")
    for taxon in taxa[:3]:
        leaf = f"leaf_{taxon}"
        tree.add_node(leaf, taxon)
        tree.add_edge("internal_0", leaf)
    for i, taxon in enumerate(taxa[3:], start=1):
        edges = [(u, v) for u, ns in tree.adjacency.items() for v in ns if str(u) < str(v)]
        u, v = rng.choice(edges)
        tree.remove_edge(u, v)
        internal, leaf = f"internal_{i}", f"leaf_{taxon}"
        tree.add_node(internal)
        tree.add_node(leaf, taxon)
        tree.add_edge(u, internal)
        tree.add_edge(v, internal)
        tree.add_edge(internal, leaf)
    tree.validate()
    return tree


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--taxa", type=int, nargs="+", default=[20, 50])
    parser.add_argument("--sites", type=int, nargs="+", default=[500, 1000])
    parser.add_argument("--replicates", type=int, default=3)
    parser.add_argument("--restarts", type=int, default=3,
                        help="Independent single-start runs per mode and dataset")
    parser.add_argument("--evaluations", type=int, default=5000)
    parser.add_argument("--seed", type=int, default=11)
    parser.add_argument("--no-views", action="store_true")
    parser.add_argument("--output", default="results/internal_benchmark.csv")
    args = parser.parse_args()
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    fields = ["taxa", "sites", "replicate", "restart", "mode", "score", "best_known_score",
              "reached_best_known", "rf_to_true", "evaluations", "moves_per_second",
              "accepted_moves", "elapsed_seconds", "traced_peak_memory_bytes", "seed"]
    trajectory_path = output.with_name(output.stem + "_trajectory.csv")
    with output.open("w", newline="", encoding="utf-8") as handle, \
         trajectory_path.open("w", newline="", encoding="utf-8") as trajectory_handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        trajectory_writer = csv.DictWriter(trajectory_handle, fieldnames=[
            "taxa", "sites", "replicate", "restart", "mode",
            "elapsed_seconds", "evaluations", "best_score", "seed"
        ])
        trajectory_writer.writeheader()
        for n_taxa in args.taxa:
            if n_taxa < 3:
                raise ValueError("Each benchmark tree needs at least three taxa.")
            for n_sites in args.sites:
                for replicate in range(args.replicates):
                    seed = args.seed + n_taxa * 100000 + n_sites * 10 + replicate
                    taxa = [f"T{i:03d}" for i in range(n_taxa)]
                    truth = random_binary_tree(taxa, seed)
                    alignment = simulate_alignment(truth, n_sites=n_sites, seed=seed + 1)
                    for mode in ("hill", "annealing", "great-deluge"):
                        run_results = []
                        for restart in range(args.restarts):
                            run_seed = seed + restart + 2
                            tracemalloc.start()
                            result = search_with_restarts(
                                alignment, mode=mode, restarts=1,
                                max_evaluations=args.evaluations, seed=run_seed,
                                use_views=not args.no_views
                            )
                            _, peak = tracemalloc.get_traced_memory()
                            tracemalloc.stop()
                            run_results.append((restart, run_seed, result, peak))
                        best_known = min(item[2].score for item in run_results)
                        for restart, run_seed, result, peak in run_results:
                            writer.writerow({
                                "taxa": n_taxa, "sites": n_sites, "replicate": replicate,
                                "restart": restart, "mode": mode, "score": result.score,
                                "best_known_score": best_known,
                                "reached_best_known": result.score == best_known,
                                "rf_to_true": robinson_foulds(result.tree, truth),
                                "evaluations": result.evaluations,
                                "moves_per_second": (result.evaluations / result.elapsed_seconds
                                                     if result.elapsed_seconds else 0.0),
                                "accepted_moves": result.accepted_moves,
                                "elapsed_seconds": f"{result.elapsed_seconds:.6f}",
                                "traced_peak_memory_bytes": peak, "seed": run_seed
                            })
                            for elapsed, evaluations, best_score in result.history:
                                trajectory_writer.writerow({
                                    "taxa": n_taxa, "sites": n_sites, "replicate": replicate,
                                    "restart": restart, "mode": mode,
                                    "elapsed_seconds": elapsed, "evaluations": evaluations,
                                    "best_score": best_score, "seed": run_seed
                                })
                            handle.flush()
                            trajectory_handle.flush()
    print(f"Wrote {output} and {trajectory_path}")


if __name__ == "__main__":
    main()
