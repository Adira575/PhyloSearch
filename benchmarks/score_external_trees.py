"""Score Newick trees produced by external tools on the same alignment."""

import argparse
import csv
from pathlib import Path

from phylosearch.alignment import read_fasta, read_phylip
from phylosearch.metrics import robinson_foulds
from phylosearch.newick import loads_newick
from phylosearch.parsimony import sankoff_score


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("alignment")
    parser.add_argument("--format", choices=("fasta", "phylip"), default="fasta")
    parser.add_argument("--tree", nargs="+", required=True,
                        help="Files containing one Newick tree each")
    parser.add_argument("--tool", required=True, help="External tool name")
    parser.add_argument("--version", default="unknown")
    parser.add_argument("--true-tree", help="Known generating tree for simulated data")
    parser.add_argument("--output", default="results/external_tree_scores.csv")
    args = parser.parse_args()
    alignment = read_fasta(args.alignment) if args.format == "fasta" else read_phylip(args.alignment)
    truth = loads_newick(Path(args.true_tree).read_text(encoding="utf-8")) if args.true_tree else None
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=[
            "dataset", "tool", "version", "tree_file", "parsimony_score", "rf_to_truth"
        ])
        writer.writeheader()
        for tree_path in args.tree:
            tree = loads_newick(Path(tree_path).read_text(encoding="utf-8"))
            writer.writerow({
                "dataset": Path(args.alignment).name, "tool": args.tool,
                "version": args.version, "tree_file": tree_path,
                "parsimony_score": sankoff_score(tree, alignment),
                "rf_to_truth": robinson_foulds(tree, truth) if truth else ""
            })
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
