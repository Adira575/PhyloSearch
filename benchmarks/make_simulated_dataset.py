"""Write a reproducible simulated benchmark dataset with a known true tree.

Model: random unrooted binary topology (random edge insertion), branch lengths
drawn from an exponential distribution, sequences evolved under Jukes-Cantor
(JC69) with discrete Gamma rate heterogeneity across sites (4 categories).
Uses NumPy only, so no Seq-Gen installation is needed. All randomness comes
from one seed, so re-running with the same arguments gives identical files.

Output directory (default benchmarks/data/sim_t<taxa>_s<sites>_bl<mean branch>_seed<seed>/,
e.g. sim_t20_s2500_bl0p05_seed1):
  alignment.phy   sequential PHYLIP (PhyloSearch, MPBoot, IQ-TREE)
  alignment.fasta FASTA (PhyloSearch, MPBoot, IQ-TREE)
  alignment.tnt   TNT xread matrix (TNT: `proc alignment.tnt;`)
  true_tree.nwk   generating tree with branch lengths (for RF to truth)
  params.json     all simulation parameters and summary statistics

Example:
  python benchmarks/make_simulated_dataset.py --taxa 20 --sites 2500 --seed 1
"""

from __future__ import annotations

import argparse
import json
from math import gamma as gamma_function
from pathlib import Path

import numpy as np

STATES = np.array(list("ACGT"))


def random_topology(n_taxa: int, rng: np.random.Generator, mean_branch: float):
    """Return (edges, lengths, taxa). Leaves are 0..n-1, internal nodes n.."""
    taxa = [f"T{i + 1:03d}" for i in range(n_taxa)]
    centre = n_taxa
    edges = [(centre, 0), (centre, 1), (centre, 2)]
    next_internal = n_taxa + 1
    for leaf in range(3, n_taxa):
        u, v = edges.pop(int(rng.integers(len(edges))))
        w = next_internal
        next_internal += 1
        edges += [(u, w), (w, v), (w, leaf)]
    lengths = rng.exponential(mean_branch, size=len(edges))
    return edges, lengths, taxa


def gamma_category_rates(alpha: float, n_categories: int, rng_size: int = 200_000,
                         seed: int = 0) -> np.ndarray:
    """Mean rate per equal-probability Gamma category (mean 1 overall).

    Computed from a large fixed-seed sample instead of the incomplete Gamma
    function to stay NumPy-only; deterministic and accurate to ~1e-3.
    """
    sample = np.sort(np.random.default_rng(seed).gamma(alpha, 1.0 / alpha, rng_size))
    rates = np.array([part.mean() for part in np.array_split(sample, n_categories)])
    return rates / rates.mean()


def evolve(edges, lengths, n_taxa, n_sites, site_rates, rng):
    """Evolve JC69 sequences from the centre node outwards."""
    adjacency: dict[int, list[tuple[int, float]]] = {}
    for (u, v), length in zip(edges, lengths):
        adjacency.setdefault(u, []).append((v, length))
        adjacency.setdefault(v, []).append((u, length))
    root = n_taxa
    seqs = {root: rng.integers(4, size=n_sites)}
    stack = [(root, -1)]
    while stack:
        node, parent = stack.pop()
        for child, length in adjacency[node]:
            if child == parent:
                continue
            # JC69: probability that the state is redrawn uniformly from ACGT
            # is 1 - exp(-4/3 * r * t); the redraw may hit the same base.
            p_redraw = 1.0 - np.exp(-4.0 / 3.0 * site_rates * length)
            redraw = rng.random(n_sites) < p_redraw
            new = seqs[node].copy()
            new[redraw] = rng.integers(4, size=int(redraw.sum()))
            seqs[child] = new
            stack.append((child, node))
    return np.vstack([seqs[i] for i in range(n_taxa)])


def newick(edges, lengths, taxa, n_taxa) -> str:
    adjacency: dict[int, list[tuple[int, float]]] = {}
    for (u, v), length in zip(edges, lengths):
        adjacency.setdefault(u, []).append((v, length))
        adjacency.setdefault(v, []).append((u, length))

    def render(node, parent):
        if node < n_taxa:
            return taxa[node]
        parts = [f"{render(child, node)}:{length:.6f}"
                 for child, length in adjacency[node] if child != parent]
        return "(" + ",".join(parts) + ")"

    return render(n_taxa, -1) + ";"


def summary(matrix: np.ndarray) -> dict:
    n_sites = matrix.shape[1]
    informative = variable = 0
    for column in matrix.T:
        counts = np.bincount(column, minlength=4)
        if (counts > 0).sum() > 1:
            variable += 1
        if (counts >= 2).sum() >= 2:
            informative += 1
    distinct_patterns = len({column.tobytes() for column in matrix.T})
    base_freqs = np.bincount(matrix.ravel(), minlength=4) / matrix.size
    return {"variable_sites": variable, "parsimony_informative_sites": informative,
            "distinct_site_patterns": distinct_patterns, "n_sites": n_sites,
            "base_frequencies": dict(zip("ACGT", np.round(base_freqs, 4).tolist()))}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--taxa", type=int, default=20)
    parser.add_argument("--sites", type=int, default=2500)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--mean-branch", type=float, default=0.05,
                        help="Mean branch length (expected substitutions/site)")
    parser.add_argument("--alpha", type=float, default=0.5,
                        help="Gamma shape for rate heterogeneity (smaller = more variable)")
    parser.add_argument("--categories", type=int, default=4)
    parser.add_argument("--outdir", default=None)
    args = parser.parse_args()
    if args.taxa < 4:
        raise SystemExit("Need at least 4 taxa.")

    rng = np.random.default_rng(args.seed)
    edges, lengths, taxa = random_topology(args.taxa, rng, args.mean_branch)
    rates = gamma_category_rates(args.alpha, args.categories)
    site_rates = rates[rng.integers(args.categories, size=args.sites)]
    matrix = evolve(edges, lengths, args.taxa, args.sites, site_rates, rng)

    # Decimal point written as "p" (0.05 -> 0p05) to keep folder names portable.
    branch_tag = f"{args.mean_branch:g}".replace(".", "p")
    outdir = Path(args.outdir or Path(__file__).parent / "data" /
                  f"sim_t{args.taxa}_s{args.sites}_bl{branch_tag}_seed{args.seed}")
    outdir.mkdir(parents=True, exist_ok=True)
    rows = ["".join(STATES[row]) for row in matrix]
    width = max(10, max(len(t) for t in taxa) + 1)

    with open(outdir / "alignment.phy", "w", encoding="utf-8", newline="\n") as fh:
        fh.write(f"{args.taxa} {args.sites}\n")
        for name, seq in zip(taxa, rows):
            fh.write(f"{name.ljust(width)}{seq}\n")
    with open(outdir / "alignment.fasta", "w", encoding="utf-8", newline="\n") as fh:
        for name, seq in zip(taxa, rows):
            fh.write(f">{name}\n")
            fh.writelines(seq[i:i + 80] + "\n" for i in range(0, len(seq), 80))
    with open(outdir / "alignment.tnt", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("nstates dna;\nxread\n")
        fh.write(f"'simulated JC69+G, seed {args.seed}'\n{args.sites} {args.taxa}\n")
        for name, seq in zip(taxa, rows):
            fh.write(f"{name} {seq}\n")
        fh.write(";\nproc /;\n")
    with open(outdir / "true_tree.nwk", "w", encoding="utf-8", newline="\n") as fh:
        fh.write(newick(edges, lengths, taxa, args.taxa) + "\n")

    params = {
        "generator": "benchmarks/make_simulated_dataset.py",
        "model": "JC69+G", "seed": args.seed, "n_taxa": args.taxa,
        "mean_branch_length": args.mean_branch, "gamma_alpha": args.alpha,
        "gamma_categories": args.categories,
        "gamma_category_rates": np.round(rates, 4).tolist(),
        "tree_length": round(float(lengths.sum()), 4),
        **summary(matrix),
    }
    (outdir / "params.json").write_text(json.dumps(params, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {outdir}")
    print(json.dumps({k: params[k] for k in ("tree_length", "variable_sites",
                      "parsimony_informative_sites", "distinct_site_patterns")}))


if __name__ == "__main__":
    main()
