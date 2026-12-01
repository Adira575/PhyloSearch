# Project plan

This checklist follows the BIOINF4103 Topic 2 sheet. Items marked implemented are
present in the repository; the team must still run and review the tests on its own
machine and complete the study and hand-in.

## Required implementation

- [x] Alignment parsing: aligned FASTA and sequential PHYLIP
- [x] Site-pattern compression with multiplicities
- [x] Unrooted binary tree graph and Newick reader/writer
- [x] Sankoff scoring for arbitrary supplied state-cost matrices
- [x] Fitch unit-cost special case
- [x] Seeded random-order stepwise addition
- [x] Neighbour-joining alternative starting tree
- [x] NNI enumeration, application and undo
- [x] Five-taxon NNI-neighbourhood tests
- [x] Directional subtree views and O(patterns × states²) local NNI score formula
- [x] Hill climbing, simulated annealing and great deluge
- [x] Random restarts for all three search modes
- [x] CLI, aligned FASTA/PHYLIP input and Newick output with score
- [x] Exhaustive enumeration and optimal-score helper for up to eight taxa
- [ ] Path-local cache invalidation/recomputation after accepted NNI (current implementation safely rebuilds the cache)
- [ ] Execute and verify full test suite on the team's environment

## Group extension

- [x] Parsimony bootstrap implemented as an optional extension
- [ ] Confirm with all five group members and tutor that bootstrap is the chosen extension
- [ ] Benchmark bootstrap support and runtime, and describe its limitations

## Experimental study

- [x] Reproducible simulated-data runner with known true trees
- [x] Plotting script for score/runtime results
- [x] Directional-view versus full-Sankoff microbenchmark
- [ ] Run realistic sizes: 20–200 taxa and 500–5,000 sites
- [ ] Obtain real alignments from TreeBASE or mitochondrial genomes
- [ ] Install and benchmark MPBoot and TNT; record versions and exact commands
- [ ] Report score/time, restart success fraction, NNI moves/sec, RF distances and memory
- [ ] Produce figures/tables and a written interpretation of the results

## Submission materials

- [ ] Weekly meeting log and five-member contribution statement
- [ ] 20-minute presentation (27 Jan 2027)
- [ ] Approximately five-page report using the Ilias template (due 7 Feb 2027)
- [ ] Final code, tests, scripts, data provenance/instructions, slides and report handed in
