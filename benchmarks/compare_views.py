"""Measure directional-view NNI evaluation against full Sankoff rescoring."""

import argparse
import csv
import random
import time
from pathlib import Path

from phylosearch.metrics import robinson_foulds
from phylosearch.parsimony import sankoff_score
from phylosearch.simulation import simulate_alignment
from phylosearch.starting_tree import stepwise_addition
from phylosearch.views import fast_nni_neighbours


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--taxa", type=int, default=20)
    parser.add_argument("--sites", type=int, default=500)
    parser.add_argument("--seed", type=int, default=19)
    parser.add_argument("--output", default="results/view_speed.csv")
    args = parser.parse_args()
    rng = random.Random(args.seed)
    taxa = [f"T{i:03d}" for i in range(args.taxa)]
    # Build a deterministic seed tree through a random synthetic alignment.
    seed_alignment = __import__("phylosearch.alignment", fromlist=["Alignment"]).Alignment(
        {taxon: "A" * args.sites for taxon in taxa}
    )
    tree = stepwise_addition(seed_alignment, seed=args.seed)
    alignment = simulate_alignment(tree, n_sites=args.sites, seed=args.seed + 1)
    candidates = list(fast_nni_neighbours(tree, alignment))
    full_start = time.perf_counter()
    full_scores = [sankoff_score(candidate, alignment) for _, candidate, _ in candidates]
    full_seconds = time.perf_counter() - full_start
    view_start = time.perf_counter()
    view_scores = [score for _, _, score in fast_nni_neighbours(tree, alignment)]
    view_seconds = time.perf_counter() - view_start
    if full_scores != view_scores:
        raise AssertionError("Directional-view scores disagree with full Sankoff scores.")
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            "taxa", "sites", "nni_moves", "full_seconds", "views_seconds",
            "speedup", "scores_equal", "seed"
        ])
        writer.writeheader()
        writer.writerow({
            "taxa": args.taxa, "sites": args.sites, "nni_moves": len(candidates),
            "full_seconds": full_seconds, "views_seconds": view_seconds,
            "speedup": full_seconds / view_seconds if view_seconds else "inf",
            "scores_equal": True, "seed": args.seed
        })
    print(f"Full Sankoff: {full_seconds:.6f}s; views: {view_seconds:.6f}s")


if __name__ == "__main__":
    main()
