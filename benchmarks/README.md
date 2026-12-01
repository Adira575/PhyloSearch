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

## External competitor tree scoring

After running MPBoot/IQ-TREE or TNT with the settings agreed by the group, save
each final tree as a Newick file and score it on the identical alignment:

```bash
python benchmarks/score_external_trees.py data/example.fasta \
  --tool MPBoot --version "recorded-version" --tree results/mpboot.nwk \
  --true-tree data/known_tree.nwk
```

Repeat with `--tool TNT` and with IQ-TREE's parsimony starting-tree output.
For real alignments omit `--true-tree`; the script reports parsimony score
and should be supplemented with RF distances between the competitor trees.
Record external wall time and peak memory from the tool's own run logs or
operating-system measurements; do not infer them from tree files.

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
