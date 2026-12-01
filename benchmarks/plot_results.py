"""Plot final score/runtime and best-score trajectories from benchmark CSV files."""

import argparse
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("csv_file")
    parser.add_argument("--trajectory-csv")
    parser.add_argument("--output-dir", default="results/figures")
    args = parser.parse_args()
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    groups = defaultdict(list)
    with open(args.csv_file, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            groups[(row["mode"], int(row["taxa"]), int(row["sites"]))].append(row)
    for (mode, taxa, sites), rows in groups.items():
        fig, ax = plt.subplots()
        ax.scatter([float(r["elapsed_seconds"]) for r in rows],
                   [float(r["score"]) for r in rows])
        ax.set_xlabel("Wall-clock time (seconds)")
        ax.set_ylabel("Final parsimony score")
        ax.set_title(f"{mode}: {taxa} taxa, {sites} sites")
        fig.tight_layout()
        fig.savefig(out / f"{mode}_{taxa}taxa_{sites}sites_final.png", dpi=160)
        plt.close(fig)

    if args.trajectory_csv:
        trajectories = defaultdict(list)
        with open(args.trajectory_csv, newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                key = (row["mode"], int(row["taxa"]), int(row["sites"]),
                       int(row["replicate"]), int(row["restart"]))
                trajectories[key].append(row)
        for key, rows in trajectories.items():
            mode, taxa, sites, replicate, restart = key
            rows.sort(key=lambda row: float(row["elapsed_seconds"]))
            fig, ax = plt.subplots()
            ax.step([float(r["elapsed_seconds"]) for r in rows],
                    [float(r["best_score"]) for r in rows], where="post")
            ax.set_xlabel("Wall-clock time (seconds)")
            ax.set_ylabel("Best parsimony score so far")
            ax.set_title(f"{mode}: {taxa} taxa, {sites} sites, run {replicate}-{restart}")
            fig.tight_layout()
            fig.savefig(out / f"{mode}_{taxa}_{sites}_{replicate}_{restart}_time.png", dpi=160)
            plt.close(fig)

            fig, ax = plt.subplots()
            ax.step([int(r["evaluations"]) for r in rows],
                    [float(r["best_score"]) for r in rows], where="post")
            ax.set_xlabel("NNI moves evaluated")
            ax.set_ylabel("Best parsimony score so far")
            ax.set_title(f"{mode}: {taxa} taxa, {sites} sites, run {replicate}-{restart}")
            fig.tight_layout()
            fig.savefig(out / f"{mode}_{taxa}_{sites}_{replicate}_{restart}_moves.png", dpi=160)
            plt.close(fig)


if __name__ == "__main__":
    main()
