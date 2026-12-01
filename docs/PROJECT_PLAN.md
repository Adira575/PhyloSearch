# Project plan

## Milestone 1 — Correctness foundation
- [x] Alignment object and FASTA/sequential-PHYLIP readers
- [x] Site-pattern compression
- [x] Unrooted tree graph and basic Newick input/output
- [x] Sankoff scorer and unit-cost Fitch entry point
- [ ] Expand validation and hand-worked test cases

## Milestone 2 — Starting trees and local moves
- [ ] Stepwise-addition starting tree
- [ ] NNI move enumeration, apply, and undo
- [ ] Neighbour-joining starting tree (alternative)

## Milestone 3 — Search
- [ ] Hill climbing
- [ ] Simulated annealing
- [ ] Great deluge
- [ ] Random restarts

## Milestone 4 — Performance
- [ ] Directional subtree views
- [ ] Lazy cache invalidation
- [ ] Fast NNI evaluation and benchmark

## Milestone 5 — Evaluation and reporting
- [ ] Exhaustive optimum checks for small taxon counts
- [ ] Simulated and real alignment benchmarks
- [ ] Compare against MPBoot/TNT and report RF distance, score, and runtime

The group should agree on one extension (for example SPR, bit-parallel Fitch, multithreaded restarts, strict consensus, or parsimony bootstrap) and record the choice here.
