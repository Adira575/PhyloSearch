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
| `sim_t20_s2500_bl0p05_seed2` | 20 | 2500 | 0.05 | 1052 | 1160 | 3906 |
| `sim_t20_s2500_bl0p15_seed2` | 20 | 2500 | 0.15 | 1561 | 1670 | 8431 |
| `sim_t50_s2500_bl0p05_seed2` | 50 | 2500 | 0.05 | 1585 | 1668 | 9621 |
| `sim_t50_s2500_bl0p15_seed2` | 50 | 2500 | 0.15 | 1994 | 2053 | 19639 |
| `sim_t100_s2500_bl0p05_seed2` | 100 | 2500 | 0.05 | 1871 | 1964 | 19609 |
| `sim_t100_s2500_bl0p15_seed2` | 100 | 2500 | 0.15 | 2123 | 2216 | 40855 |
| `sim_t20_s2500_bl0p05_seed3` | 20 | 2500 | 0.05 | 1121 | 1130 | 3690 |
| `sim_t20_s2500_bl0p15_seed3` | 20 | 2500 | 0.15 | 1600 | 1655 | 7874 |
| `sim_t50_s2500_bl0p05_seed3` | 50 | 2500 | 0.05 | 1635 | 1754 | 11342 |
| `sim_t50_s2500_bl0p15_seed3` | 50 | 2500 | 0.15 | 2009 | 2087 | 23315 |
| `sim_t100_s2500_bl0p05_seed3` | 100 | 2500 | 0.05 | 1861 | 1997 | 22719 |
| `sim_t100_s2500_bl0p15_seed3` | 100 | 2500 | 0.15 | 2160 | 2269 | 45843 |
| `sim_t20_s2500_bl0p05_seed4` | 20 | 2500 | 0.05 | 1185 | 1239 | 4458 |
| `sim_t20_s2500_bl0p15_seed4` | 20 | 2500 | 0.15 | 1649 | 1729 | 8972 |
| `sim_t50_s2500_bl0p05_seed4` | 50 | 2500 | 0.05 | 1587 | 1690 | 10436 |
| `sim_t50_s2500_bl0p15_seed4` | 50 | 2500 | 0.15 | 1977 | 2070 | 21568 |
| `sim_t100_s2500_bl0p05_seed4` | 100 | 2500 | 0.05 | 1826 | 1970 | 21497 |
| `sim_t100_s2500_bl0p15_seed4` | 100 | 2500 | 0.15 | 2135 | 2252 | 44865 |

All use JC69 + Gamma (alpha 0.5, 4 categories), with data seeds 1 to 4. Folder names write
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
In 19 of the 24 datasets the search finds trees shorter than the true tree, so RF to truth measures MP accuracy, not search correctness.

## Real (no true tree known)

Written with `benchmarks/make_real_dataset.py` from published alignments. The exact
download address of each file is in its `params.json`.

| Folder | Taxa | Sites | Informative sites | Patterns | Gaps/missing | Source |
|---|---|---|---|---|---|---|
| `real_tetrapods_18S` | 27 | 1949 | 206 | 934 | 20 % | TreeBASE M336 |
| `real_mammals_COII_cytb` | 57 | 1824 | 953 | 1037 | 0 % | TreeBASE M1809 |
| `real_fungi_28S` | 63 | 1008 | 229 | 407 | 21 % | TreeBASE M755 |
| `real_mammals_ND5` | 111 | 1836 | 1281 | 1393 | 1 % | github.com/stamatak/test-Datasets, 128 |

The TreeBASE sets are data sets 1, 8 and 9 in Lakner et al. (2008), Systematic Biology.
Taxa with a sequence identical to an earlier one are left out (0, 2, 1 and 17 taxa).
They never change the parsimony score, and some programs drop them on their own.
In `real_mammals_ND5` the identical sequences include distant relatives such as
*Tarsius* and *Lemur*, so do not read biology into its tree.

## Competitors on the same files

`benchmarks/run_external.py` gives `alignment.phy` to MPBoot and IQ-TREE and
`alignment.tnt` to TNT and scores the returned trees, see `benchmarks/README.md`.
