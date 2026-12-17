"""Command-line interface for PhyloSearch."""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from .alignment import read_fasta, read_phylip
from .newick import dumps_newick
from .parsimony import DNA_COST
from .search import search_with_restarts


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="phylosearch",
        description="Maximum-parsimony phylogenetic tree search using NNI rearrangements.",
    )
    parser.add_argument("alignment", help="Aligned FASTA or sequential PHYLIP file")
    parser.add_argument("--format", choices=("fasta", "phylip"), default="fasta")
    parser.add_argument("--cost-matrix", help="JSON file mapping state pairs to transition costs")
    parser.add_argument("--mode", choices=("hill", "annealing", "great-deluge"), default="hill")
    parser.add_argument("--start", choices=("stepwise", "nj"), default="stepwise")
    parser.add_argument("--restarts", type=int, default=5)
    parser.add_argument("--max-evaluations", type=int, default=10000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--output", default="-", help="Newick output path (default: stdout)")
    parser.add_argument("--first-improvement", action="store_true",
                        help="Hill climbing: accept the first improving NNI")
    parser.add_argument("--temperature", type=float, default=None,
                        help="Annealing start temperature (default: calibrated on the start tree)")
    parser.add_argument("--cooling-rate", type=float, default=None,
                        help="Annealing factor per evaluation (default: cool to near zero "
                             "over --max-evaluations)")
    parser.add_argument("--water-level", type=float, default=None,
                        help="Great-deluge start level (default: start score + smallest "
                             "sampled worsening)")
    parser.add_argument("--rain-rate", type=float, default=None,
                        help="Great-deluge fixed level decrease per evaluation (default: lower "
                             "the level steadily to the best score by the end of the budget)")
    parser.add_argument("--finish-fraction", type=float, default=0.7,
                        help="Great deluge: fraction of the budget after which the level "
                             "has reached the best score; the rest is a greedy phase "
                             "(default: 0.7; ignored with --rain-rate)")
    parser.add_argument("--no-views", action="store_true",
                        help="Use full Sankoff scoring for each NNI (baseline/debug mode)")
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    alignment = read_fasta(args.alignment) if args.format == "fasta" else read_phylip(args.alignment)
    cost = DNA_COST
    if args.cost_matrix:
        raw = json.loads(Path(args.cost_matrix).read_text(encoding="utf-8"))
        cost = {a: {b: float(value) for b, value in row.items()} for a, row in raw.items()}
    kwargs = {}
    if args.mode == "hill":
        kwargs["first_improvement"] = args.first_improvement
    elif args.mode == "annealing":
        kwargs.update(initial_temperature=args.temperature, cooling_rate=args.cooling_rate)
    else:
        kwargs.update(water_level=args.water_level, rain_rate=args.rain_rate,
                      finish_fraction=args.finish_fraction)
    result = search_with_restarts(
        alignment, mode=args.mode, restarts=args.restarts,
        max_evaluations=args.max_evaluations, seed=args.seed,
        cost_matrix=cost, start_method=args.start, use_views=not args.no_views, **kwargs
    )
    newick = dumps_newick(result.tree)
    output = f"{newick[:-1]}[&parsimony_score={result.score}];\n"
    if args.output == "-":
        print(output, end="")
    else:
        Path(args.output).write_text(output, encoding="utf-8")
    print(json.dumps({
        "score": result.score, "evaluations": result.evaluations,
        "accepted_moves": result.accepted_moves,
        "elapsed_seconds": result.elapsed_seconds, "mode": args.mode,
        "restarts": args.restarts, "seed": args.seed,
    }), file=__import__("sys").stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
