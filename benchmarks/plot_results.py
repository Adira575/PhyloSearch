"""Plot score/runtime summaries from run_simulated.py output."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("csv_file")
    parser.add_argument("--output-dir", default="results/figures")
    args = parser.parse_args()
    groups = defaultdict(list)
    with open(args.csv_file, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            groups[(row["mode"], int(row["taxa"]), int(row["sites"]))].append(row)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    for (mode, taxa, sites), rows in groups.items():
        fig, ax = plt.subplots()
        ax.scatter([float(r["elapsed_seconds"]) for r in rows],
                   [float(r["score"]) for r in rows])
        ax.set_xlabel("Wall-clock time (seconds)")
        ax.set_ylabel("Parsimony score")
        ax.set_title(f"{mode}: {taxa} taxa, {sites} sites")
        fig.tight_layout()
        fig.savefig(out / f"{mode}_{taxa}taxa_{sites}sites.png", dpi=160)
        plt.close(fig)


if __name__ == "__main__":
    main()
