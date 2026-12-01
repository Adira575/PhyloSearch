# PhyloSearch

A Python implementation of maximum-parsimony phylogenetic tree search for the BIOINF4103 Group Project (University of Tübingen, WS 2026/27).

## Implemented

- Aligned FASTA and sequential PHYLIP input
- Site-pattern compression with multiplicities
- Unrooted binary tree representation and Newick reader/writer
- Weighted Sankoff scoring for user-supplied state-cost matrices
- Fitch unit-cost special case
- Random-order stepwise-addition and neighbour-joining starting trees
- NNI move enumeration, application and undo
- Lazy directional subtree Sankoff views and view-based NNI scoring
- Hill climbing, simulated annealing and great-deluge search
- Random restarts, Newick output and a command-line interface
- Exhaustive enumeration of small unrooted binary trees and RF distance
- Reproducible toy DNA simulator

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

Try the other search modes with `--mode annealing` or `--mode great-deluge`.
Use `--format phylip` for sequential PHYLIP input and `--cost-matrix` to provide
a JSON state-transition matrix. Run `python -m phylosearch --help` for all options.

## Algorithm notes

Sankoff scoring uses dynamic programming over each distinct site pattern and
multiplies the pattern's optimum by its observed multiplicity. Directional
subtree messages are computed on demand and reused to score the two NNI
alternatives around an internal edge. After an accepted topology change, the
current implementation rebuilds the message cache for the new topology; the
path-local invalidation optimization remains a performance improvement to
complete and benchmark.

The neighbour-joining start uses pairwise p-distances. It is an alternative
initialization heuristic, not a substitution-model-corrected distance estimator.

## Validation and study

The tests include a four-taxon, three-site hand-checkable parsimony example,
five-taxon NNI checks, stepwise/NJ validity, and agreement between fast NNI
scores and full Sankoff recomputation. Exhaustive enumeration is intended for
small instances (up to eight taxa).

The project study should use simulated alignments with known trees and real
alignments, and compare with MPBoot and TNT under the same machine and resource
budget. Do not treat the toy simulator as a replacement for Seq-Gen or
INDELible. Record software versions, seeds, input data provenance, wall time,
peak memory, score, RF distance, and the number of moves evaluated.

## Current limitations

- PHYLIP support is sequential (one line per taxon), not interleaved.
- The CLI currently reports a best Newick tree and summary metrics; richer
  machine-readable logs and experiment plotting are separate study tasks.
- Directional cache invalidation is currently global after a topology move.
- A group-approved project extension still needs to be selected, implemented
  and evaluated. Candidate extensions from the topic sheet include SPR,
  bit-parallel Fitch, multi-threaded restarts, strict consensus, and bootstrap.

## Development

See [docs/PROJECT_PLAN.md](docs/PROJECT_PLAN.md) and [CONTRIBUTING.md](CONTRIBUTING.md).
