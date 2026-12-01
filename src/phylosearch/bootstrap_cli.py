"""CLI for parsimony bootstrap split support."""

import argparse
import json
from pathlib import Path

from .alignment import read_fasta, read_phylip
from .bootstrap import parsimony_bootstrap, write_bootstrap_tsv
from .newick import dumps_newick
from .parsimony import DNA_COST


def main(argv=None):
    parser = argparse.ArgumentParser(prog="phylosearch-bootstrap")
    parser.add_argument("alignment")
    parser.add_argument("--format", choices=("fasta", "phylip"), default="fasta")
    parser.add_argument("--replicates", type=int, default=100)
    parser.add_argument("--mode", choices=("hill", "annealing", "great-deluge"), default="hill")
    parser.add_argument("--restarts", type=int, default=2)
    parser.add_argument("--max-evaluations", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--output-prefix", default="bootstrap")
    args = parser.parse_args(argv)
    alignment = read_fasta(args.alignment) if args.format == "fasta" else read_phylip(args.alignment)
    result = parsimony_bootstrap(
        alignment, replicates=args.replicates, mode=args.mode, restarts=args.restarts,
        max_evaluations=args.max_evaluations, seed=args.seed, cost_matrix=DNA_COST
    )
    prefix = Path(args.output_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    prefix.with_suffix(".nwk").write_text(dumps_newick(result.reference.tree) + "\n",
                                           encoding="utf-8")
    write_bootstrap_tsv(result, str(prefix.with_suffix(".support.tsv")))
    print(json.dumps({
        "reference_score": result.reference.score,
        "replicates": args.replicates,
        "reference_tree": str(prefix.with_suffix(".nwk")),
        "support_table": str(prefix.with_suffix(".support.tsv"))
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
