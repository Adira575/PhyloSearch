# Benchmark datasets

## Simulated (known true tree)

Generated with `benchmarks/make_simulated_dataset.py` (NumPy only, no Seq-Gen):
random unrooted binary topology, exponential branch lengths, JC69 + discrete
Gamma (4 categories). Same arguments + seed => identical files.

| Folder | Taxa | Sites | Mean branch | Informative sites | Patterns | Fitch score of true tree |
|---|---|---|---|---|---|---|
| `sim_t20_s2500_bl0p05_seed1` | 20 | 2500 | 0.05 | 1262 | 1259 | 4623 |
| `sim_t20_s2500_bl0p15_seed1` | 20 | 2500 | 0.15 | 1727 | 1770 | 9186 |
| `sim_t50_s2500_bl0p05_seed1` | 50 | 2500 | 0.05 | 1594 | 1725 | 10510 |
| `sim_t50_s2500_bl0p15_seed1` | 50 | 2500 | 0.15 | 1994 | 2072 | 21720 |
| `sim_t100_s2500_bl0p05_seed1` | 100 | 2500 | 0.05 | 1833 | 1963 | 19742 |
| `sim_t100_s2500_bl0p15_seed1` | 100 | 2500 | 0.15 | 2107 | 2226 | 42126 |

All use JC69 + Gamma (alpha 0.5, 4 categories) and seed 1. Folder names write
the decimal point of the mean branch length as `p` (0.05 -> `bl0p05`). With the
same seed and taxon count, the 0.05 and 0.15 datasets share the same topology;
only the branch lengths are scaled by 3, so the pair isolates the effect of
more homoplasy.

Regenerate:

```bash
PYTHONHASHSEED=0 python benchmarks/make_simulated_dataset.py --taxa 20 --sites 2500 --seed 1 --mean-branch 0.05
```

Each folder contains `alignment.phy` (sequential PHYLIP), `alignment.fasta`,
`alignment.tnt` (TNT xread), `true_tree.nwk` (with branch lengths) and
`params.json` (all parameters and summary statistics).

Difficulty is mainly controlled by `--mean-branch` (longer branches = more
homoplasy, the MP tree drifts away from the true tree) and `--alpha`.
Smoke run, hill climbing, 1 start, seed 1 (raw RF count; max is 2(n-3)):
t20: bl0.05 RF 0, bl0.15 RF 2 | t50: RF 6 / 10 | t100: RF 20 / 32.
In all 0.15 sets and from 50 taxa on, the search finds trees shorter than the
true tree, so RF to truth measures MP accuracy, not search correctness.

## Competitors on the same files

Use `alignment.phy` for MPBoot and IQ-TREE and `alignment.tnt` for TNT
(exact command lines still to be fixed and recorded, see `benchmarks/README.md`).
Score their final trees with `benchmarks/score_external_trees.py ... --true-tree true_tree.nwk`.
