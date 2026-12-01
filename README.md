# PhyloSearch

A Python implementation of maximum-parsimony phylogenetic tree search for the BIOINF4103 Group Project (University of Tübingen, WS 2026/27).

## Implemented

- Aligned FASTA and sequential PHYLIP input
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
- Reproducible simulation, benchmarking and external-tree scoring scripts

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
for sequential PHYLIP input, `--cost-matrix examples/dna_cost_matrix.json`
for an explicit symmetric state-cost matrix, and `--no-views` to benchmark
full Sankoff rescoring against directional views.

Parsimony bootstrap is available as a separate command:

```bash
phylosearch-bootstrap examples/five_taxa.fasta --replicates 100 \
  --restarts 2 --max-evaluations 2000 --seed 7 --output-prefix results/bootstrap
```

Run `python -m phylosearch --help` or `phylosearch-bootstrap --help` for options.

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

- PHYLIP support is sequential (one line per taxon), not interleaved.
- The bootstrap extension is implemented; the five-member team should confirm
  that it is the extension they want to present to the tutor.
- External competitor runs, real-data acquisition, final measured results,
  weekly meeting log, five-member contribution records and final submission
  materials still require the team's participation and execution.

See [docs/PROJECT_PLAN.md](docs/PROJECT_PLAN.md),
[docs/ALGORITHMS.md](docs/ALGORITHMS.md),
[docs/REPORT_TEMPLATE.md](docs/REPORT_TEMPLATE.md),
[docs/PRESENTATION_OUTLINE.md](docs/PRESENTATION_OUTLINE.md),
[docs/MEETING_LOG_TEMPLATE.md](docs/MEETING_LOG_TEMPLATE.md) and
[benchmarks/README.md](benchmarks/README.md).
