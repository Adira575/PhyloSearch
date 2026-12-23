# Experimental study workflow

## Internal simulated benchmark

```bash
python benchmarks/run_simulated.py --taxa 20 50 --sites 500 1000 \
  --replicates 3 --restarts 3 --evaluations 5000
python benchmarks/plot_results.py results/internal_benchmark.csv \
  --trajectory-csv results/internal_benchmark_trajectory.csv
```

The simulator returns the generating tree, so RF distance to truth is known.
The final-results CSV records seed, score, success against the best score observed
across independent runs for that dataset/mode, evaluated NNI moves, moves/second,
accepted moves, elapsed time and Python-traced peak memory. A second CSV records
the best-score trajectory against wall time and evaluated moves. Run larger
settings (20–200 taxa and 500–5,000 sites) only after a smoke run; the three
search modes can be computationally expensive.

The evaluation budget is checked between complete NNI-neighbourhood scans, so
the total can exceed the requested budget by at most one neighbourhood. The
reported move count includes every neighbour whose score was computed.

## Directional-view microbenchmark

```bash
python benchmarks/compare_views.py --taxa 20 --sites 500
```

This verifies that view-based scores equal full Sankoff scores and measures
the time for both approaches on the same candidate neighbourhood, including
candidate generation in both measurements.

## Comparison with MPBoot, IQ-TREE and TNT

`run_external.py` runs the other programs on the folders in `benchmarks/data/`,
scores the returned trees with our Sankoff code and writes
`results/external_benchmark.{csv,md}` plus all trees and logs. It needs Linux;
on Windows use WSL. All programs run single-threaded.

```bash
conda env create -f benchmarks/environment-competitors.yml   # MPBoot, IQ-TREE, Python
conda activate phylosearch-bench
export PYTHONPATH=src PYTHONHASHSEED=0

python benchmarks/run_external.py --pattern "sim_*_seed1" --tools mpboot iqtree
python benchmarks/run_external.py --pattern "sim_*_seed1" --tools tnt --tnt ~/tnt/TNT-bin/tnt --append
```

| Program | Settings | What it is |
|---|---|---|
| MPBoot | defaults (100 start trees, SPR, ratchet, stops after 100 iterations without improvement) | full parsimony search |
| IQ-TREE | `-te PARS -m JC -T 1` | only the parsimony starting tree, the quick baseline |
| TNT | `xmult=hits 3 level 3` | driven search; change with `--tnt-hits`, `--tnt-level` |

TNT is not on conda. Download the Linux version from
https://www.lillo.org.ar/phylogeny/tnt/, unzip it to `~/tnt` and start
`~/tnt/TNT-bin/tnt` once by hand to accept its licence. The licence does not allow passing the program on, so do not commit it.
Publications must acknowledge the Willi Hennig Society and cite Goloboff & Morales
(2023), doi:10.1111/cla.12524.

For a fair time comparison run `run_datasets.py` in the same WSL environment on
the same machine. Trees from any other program can still be scored with
`score_external_trees.py`:

```bash
python benchmarks/score_external_trees.py alignment.phy --format phylip \
  --tool NAME --version VERSION --tree tree.nwk --true-tree true_tree.nwk
```

## Where the real datasets come from

The `real_*` datasets are published alignments. `make_real_dataset.py` does not
generate them: it downloads the finished alignment and writes it as PHYLIP, FASTA and
TNT files.

| Folder | Content | Origin | Downloaded from |
|---|---|---|---|
| `real_tetrapods_18S` | 18S rRNA, 27 tetrapods | TreeBASE M336 | [vbpi-gnn][vbpi], `DS1.fasta` |
| `real_mammals_COII_cytb` | mitochondrial genes COII and cytb, 57 mammals | TreeBASE M1809 | [vbpi-gnn][vbpi], `DS7.fasta` |
| `real_fungi_28S` | 28S rDNA, 63 fungi | TreeBASE M755 | [vbpi-gnn][vbpi], `DS8.fasta` |
| `real_mammals_ND5` | mitochondrial gene ND5, 111 mammals | test data of the RAxML authors | [stamatak/test-Datasets][raxml], `ND5.phy` |

[vbpi]: https://github.com/zcrabbit/vbpi-gnn/tree/963045d9568019eeace0d115d41321b51e18d4ce/data/hohna_datasets_fasta
[raxml]: https://github.com/stamatak/test-Datasets/tree/f4310794b04e64e94561e8c3f8d086b555e42276/DNA-Data/128/split-partitions

[TreeBASE](https://www.treebase.org) is a public database of alignments and trees from
publications. The three TreeBASE alignments were downloaded from copies in a GitHub
repository, not from TreeBASE itself. To cite them as test data, use
[Lakner et al. (2008)](https://pages.stat.wisc.edu/~larget/Papers/Lakner-etal-SysBio-2008.pdf),
which lists them as data sets 1, 8 and 9.

The script changes only two things: special characters in names become `_`, and taxa
with a sequence identical to an earlier one are left out, because they never change the
parsimony score. ND5 therefore has 111 instead of 128 taxa. The exact download address
is in each `params.json`.

In ND5 even distant relatives such as *Tarsius* and *Lemur* have identical sequences,
which is not biologically plausible. Use this dataset only to test the search and draw
no biological conclusions from its tree. Sizes and statistics of all datasets are in
[data/README.md](data/README.md).

## Required external comparison

The course topic sheet names MPBoot (IQ-TREE family) and TNT, with IQ-TREE's
parsimony starting tree as a quick baseline. Install and record exact versions
of the tools on the same machine used for PhyloSearch. Use the same alignment
files and document the exact command line, settings, CPU allocation, and
stopping budget for each tool. Preserve raw logs and parse the final tree and
score into a separate CSV with columns:

`dataset,tool,version,score,elapsed_seconds,peak_memory_bytes,rf_to_truth,seed`

For real alignments there is no known true tree; compare against the best
competitor tree and report RF distance between inferred trees. Do not mix
simulated and real-data RF interpretations.

## Required figures and discussion

- Score against elapsed time and number of NNI evaluations for multiple runs.
- Fraction of restarts reaching the best-known score.
- RF distance to the true tree for simulations, and to competitor trees for real data.
- NNI evaluations per second against number of taxa and distinct site patterns.
- Fast directional-view evaluation versus full Sankoff recomputation.
- Honest explanation of speed/quality gaps, including Python overhead and the
  trade-offs of stepwise addition, NNI-only search and the chosen extension.

No benchmark numbers are committed as measured results until the scripts have
actually been run on the documented machine and the competitor runs completed.
