# PhyloSearch

A Python implementation of maximum-parsimony phylogenetic tree search for the BIOINF4103 Group Project (University of Tübingen, WS 2026/27).

## Implemented

- Aligned FASTA and PHYLIP input (one line per taxon, interleaved or wrapped)
- Site-pattern compression with multiplicities
- Unrooted binary tree representation and Newick reader/writer
- Weighted Sankoff scoring for user-supplied symmetric state-cost matrices
- Fitch unit-cost special case
- Random-order stepwise-addition and neighbour-joining starting trees
- NNI move enumeration, application and undo
- Lazy directional subtree Sankoff views, fast NNI scoring and path-local invalidation
- Hill climbing, simulated annealing and great-deluge search
- Random restarts, Newick output and a command-line interface
- Exhaustive enumeration and optimal-score helper for up to eight taxa
- Parsimony bootstrap split-support extension
- Reproducible simulation and benchmarking, including runs of MPBoot, IQ-TREE and TNT

## Code overview

The library is in `src/phylosearch/`. The command `phylosearch` starts `cli.py`, which
imports only `alignment`, `parsimony` (the default cost matrix), `search` and `newick`.
All other modules of a search are loaded by these four, mostly by `search.py`.

**A search, in the order the modules are used:**

| Module | Responsible for | Used by |
|---|---|---|
| `cli.py` | command-line options, starts the search, writes the result | command `phylosearch` |
| `alignment.py` | reading FASTA and PHYLIP, checking the alignment | almost all modules |
| `search.py` | hill climbing, simulated annealing, great deluge, random restarts | `cli`, `bootstrap` |
| `patterns.py` | merging identical columns into weighted site patterns (NumPy arrays) | `parsimony`, `views` |
| `starting_tree.py` | start trees: stepwise addition and neighbour joining | `search` |
| `tree.py` | the unrooted binary tree: nodes, edges, validity check | almost all modules |
| `nni.py` | listing, drawing, applying and undoing NNI moves | `search`, `views` |
| `views.py` | fast scoring of NNI moves and insertions from cached subtree views | `search`, `starting_tree` |
| `parsimony.py` | Sankoff and Fitch scores, default cost matrix | `views`, `search`, `starting_tree` |
| `newick.py` | reading and writing trees as Newick text | `cli`, `bootstrap_cli`, benchmarks |

**Extension, evaluation and testing** (not needed for a normal search):

| Module | Responsible for | Used by |
|---|---|---|
| `bootstrap.py` | bootstrap: resampling columns, support of each split | `bootstrap_cli` |
| `bootstrap_cli.py` | command-line options of the bootstrap | command `phylosearch-bootstrap` |
| `metrics.py` | splits of a tree, Robinson-Foulds distance | `bootstrap`, `exhaustive`, benchmarks |
| `exhaustive.py` | all trees and the optimal score for up to eight taxa | tests |
| `simulation.py` | small DNA simulator for known trees | tests, benchmarks |

`__main__.py` makes `python -m phylosearch` work and only calls `cli.py`. The benchmark
scripts are in [benchmarks/](benchmarks/), the tests in `tests/`. How the algorithms
work is explained in [docs/ALGORITHMS.md](docs/ALGORITHMS.md).

## Installation

Python 3.10+ is recommended.

```bash
git clone https://github.com/Adira575/PhyloSearch.git
cd PhyloSearch
python -m pip install -e ".[dev]"
pytest
```

## Quick start

```bash
phylosearch examples/five_taxa.fasta --mode hill --start stepwise \
  --restarts 5 --max-evaluations 10000 --seed 7 --output best_tree.nwk
```

Try `--mode annealing` or `--mode great-deluge`. Use `--format phylip`
for PHYLIP input, `--cost-matrix examples/ts_tv_cost_matrix.json`
for an explicit symmetric state-cost matrix (here: transitions cost 1,
transversions cost 2), and `--no-views` to benchmark
full Sankoff rescoring against directional views.

Parsimony bootstrap is available as a separate command:

```bash
phylosearch-bootstrap examples/five_taxa.fasta --replicates 100 \
  --restarts 2 --max-evaluations 2000 --seed 7 --output-prefix results/bootstrap
```

Run `python -m phylosearch --help` or `phylosearch-bootstrap --help` for options.

## Running the benchmarks

The benchmarks compare our search modes (a single hill climbing descent, hill climbing
with restarts, simulated annealing, great deluge) with MPBoot, IQ-TREE's parsimony
starting tree and TNT. MPBoot has no Windows package on conda, so run them on
Linux or, on Windows, in WSL (Ubuntu). All commands start in the repository folder.

**1. Set up once.** This installs Python, MPBoot and IQ-TREE; it needs conda, e.g.
[Miniforge](https://github.com/conda-forge/miniforge).

```bash
conda env create -f benchmarks/environment-competitors.yml
```

TNT has to be installed by hand, see [benchmarks/README.md](benchmarks/README.md).

**2. In every new terminal:**

```bash
conda activate phylosearch-bench
export PYTHONPATH=src PYTHONHASHSEED=0
```

**3. Short demo on one dataset** (20 taxa, under a minute). It writes to
`results/demo_*` and leaves the measured results alone.

```bash
python benchmarks/run_datasets.py --pattern sim_t20_s2500_bl0p05_seed1 \
  --output results/demo_ours.csv
python benchmarks/run_external.py --pattern sim_t20_s2500_bl0p05_seed1 \
  --tools mpboot iqtree --ours results/demo_ours.csv --output results/demo_external.csv
```

**4. Full benchmark** on all simulated datasets. The first two commands replace the
files in `results/`; `--append` adds the TNT runs to the second one. Our own searches
take roughly 40 minutes, the other programs a few minutes. Run one command after the
other, because parallel runs distort the times.

```bash
python benchmarks/run_datasets.py
python benchmarks/run_external.py --pattern "sim_*" --tools mpboot iqtree
python benchmarks/run_external.py --pattern "sim_*" --tools tnt --tnt ~/tnt/TNT-bin/tnt --append
```

**5. Real data.** The same two scripts on the `real_*` datasets, with their own result
files, so that simulated and real results stay apart:

```bash
python benchmarks/run_datasets.py --pattern "real_*" --output results/real_ours.csv
python benchmarks/run_external.py --pattern "real_*" --tools mpboot iqtree tnt \
  --tnt ~/tnt/TNT-bin/tnt --ours results/real_ours.csv --output results/real_external.csv
```

| Result file | Content |
|---|---|
| `results/datasets_benchmark.md` | our own search modes |
| `results/external_benchmark.md` | all programs side by side |
| `results/real_ours.md`, `results/real_external.md` | the same for the real datasets |
| the `.csv` files next to them | every single run |

The tables show how often each program finds the best known score, how far off it is
on average, the Robinson-Foulds distance to the true tree (real data: to the nearest
best tree of MPBoot or TNT) and the time per run. All
trees are scored with our Sankoff code. Compare times only if both scripts ran in the
same environment. The datasets are described in
[benchmarks/data/README.md](benchmarks/data/README.md).

## Algorithm notes

Sankoff scoring uses dynamic programming over each distinct site pattern and
multiplies the optimum by its multiplicity. The unrooted-tree implementation
requires a symmetric, non-negative transition-cost matrix so the score does
not depend on the arbitrary computational root. Directional subtree messages
are computed on demand and reused to score the two NNI alternatives around an
internal edge in O(patterns × states²) time per move. When an NNI is accepted,
messages whose components intersect the edited central edge are invalidated;
unaffected subtree messages are retained and recomputed lazily.

The neighbour-joining start uses pairwise p-distances. It is an alternative
initialization heuristic, not a substitution-model-corrected distance estimator.
The simulated DNA generator is a transparent toy model for reproducible tests,
not a replacement for Seq-Gen or INDELible.

## Validation and study

Tests cover the four-taxon, three-site hand-checkable example, five-taxon NNI
neighbourhoods, stepwise/NJ validity, exhaustive small-tree counts, and
agreement between view-based NNI scores and full Sankoff recomputation.
The exhaustive helper refuses more than eight taxa.

The study scripts are in [benchmarks/](benchmarks/). The required external
comparison is with MPBoot and TNT, with IQ-TREE's parsimony starting tree as
an additional baseline. Use identical input alignments, machine, CPU limits
and stopping budgets. Record versions, seeds, provenance, wall time, peak
memory, score, RF distance and NNI evaluations. Do not report unrun numbers.

## Important scope notes

- PHYLIP names end at the first whitespace; names containing spaces are not supported.
- The bootstrap extension is implemented; it still has to be confirmed with
  the tutor as the group's extension.
- The runs on real data are still open.

## Team

Two-person group: Adira575 and FlxLfr. Contributions and meetings are recorded
in [docs/MEETING_LOG.md](docs/MEETING_LOG.md).

See [docs/PROJECT_PLAN.md](docs/PROJECT_PLAN.md),
[docs/ALGORITHMS.md](docs/ALGORITHMS.md) and
[benchmarks/README.md](benchmarks/README.md).
