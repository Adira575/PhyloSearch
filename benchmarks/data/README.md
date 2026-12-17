# Benchmark datasets

## Simulated (known true tree)

Generated with `benchmarks/make_simulated_dataset.py` (NumPy only, no Seq-Gen):
random unrooted binary topology, exponential branch lengths, JC69 + discrete
Gamma (4 categories). Same arguments + seed => identical files.

| Folder | Taxa | Sites | Mean branch | alpha | Informative sites | Patterns | Fitch score of true tree |
|---|---|---|---|---|---|---|---|
| `sim_t20_s2500_seed1` | 20 | 2500 | 0.05 | 0.5 | 1262 | 1259 | 4623 |

Regenerate:

```bash
PYTHONHASHSEED=0 python benchmarks/make_simulated_dataset.py --taxa 20 --sites 2500 --seed 1
```

Each folder contains `alignment.phy` (sequential PHYLIP), `alignment.fasta`,
`alignment.tnt` (TNT xread), `true_tree.nwk` (with branch lengths) and
`params.json` (all parameters and summary statistics).

Difficulty is mainly controlled by `--mean-branch` (longer branches = more
homoplasy, the MP tree drifts away from the true tree) and `--alpha`.
With seed 1 and 20 taxa: mean branch 0.05 -> search finds the true tree;
0.15 -> hill climbing finds a tree 16 steps shorter than the true tree (RF 2); 0.3 -> 14 steps shorter, RF 4.

## Competitors on the same files

```bash
# MPBoot (parsimony search)
mpboot -s alignment.phy -pre mpboot_t20 -seed 1
# IQ-TREE parsimony starting tree only
iqtree2 -s alignment.phy -n 0 -m JC -pre iqpars_t20 -seed 1
# TNT (inside tnt): proc alignment.tnt; mult=replic 10; export -mpboot_t20.tre;
```

Then score the resulting trees with `benchmarks/score_external_trees.py`
using `--true-tree true_tree.nwk`.
