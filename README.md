# PhyloSearch

A Python implementation of maximum-parsimony phylogenetic tree search for the BIOINF4103 Group Project (University of Tübingen, WS 2026/27).

## Project status

The repository starts with the core data model and correctness-first utilities. Search heuristics and optimized NNI evaluation will be added in later milestones.

## Planned components

- Alignment input (FASTA and sequential PHYLIP)
- Site-pattern compression
- Unrooted tree representation and Newick I/O
- Sankoff parsimony scoring (Fitch is the unit-cost special case)
- Stepwise-addition starting trees
- NNI neighbourhood generation and fast local score updates
- Hill climbing, simulated annealing, and great-deluge search
- Reproducible benchmarks and tests

## Installation

Python 3.10+ is recommended.

```bash
python -m pip install -e ".[dev]"
pytest
```

## Quick start

The command-line interface will be added as the project develops. Core functions are available from the `phylosearch` package.

## Input assumptions

Sequences in one alignment must have equal length. The initial implementation supports DNA symbols and treats ambiguous/missing symbols as unknown states during parsimony scoring.

## Development

See [docs/PROJECT_PLAN.md](docs/PROJECT_PLAN.md) for milestones and [CONTRIBUTING.md](CONTRIBUTING.md) for coding conventions.
