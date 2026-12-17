# Algorithm guide

This document describes the implementation at a level suitable for code review and
the project presentation. Symbols and conventions are defined here so all team
members can explain the same implementation.

## 1. Alignment and site patterns

An alignment contains one equal-length sequence per taxon. A site pattern is the
vector of observed symbols at one column, in the alignment's taxon order. Identical
columns are stored once with an integer multiplicity. If pattern p has weight
w(p), its contribution to the tree score is w(p) times the minimum cost for p.

## 2. Sankoff dynamic programming

For a node v, a state a, and its children C(v), define

`D_v(a) = sum_{u in C(v)} min_b (c(a,b) + D_u(b))`

At a leaf, D_v(a) is zero for an observed compatible state and infinity otherwise.
For an ambiguous or missing observation, all matrix states are compatible. The
site score is min_a D_root(a). The tree score is the sum of site-pattern scores
multiplied by their weights. The implementation uses an arbitrary internal node
as a computational root. Because the tree is unrooted, this implementation
requires a symmetric, non-negative transition-cost matrix; asymmetric costs
would make the score depend on the arbitrary root orientation.

Fitch scoring is the unit transition-cost special case. It is included as a
cross-check for the DNA alphabet.

## 3. Starting trees

Stepwise addition starts with three taxa. Remaining taxa are inserted in a seeded
random order. For each insertion, every current edge is subdivided and the new
taxon is attached; the candidate with the lowest Sankoff score is retained.
Ties are broken using the seeded random generator.

The alternative neighbour-joining start uses pairwise p-distances, repeatedly
joins the pair minimizing the standard Q criterion, and joins the final three
clusters to one central node. It is an initialization heuristic; it is not the
parsimony objective itself.

## 4. Nearest-neighbour interchange

An internal edge connects two degree-three vertices. Each endpoint has two
incident subtrees, so there are exactly two alternative ways to exchange one
subtree across the central edge. Applying a move removes two incident edges and
adds the crossed pair. Undo performs the inverse operation. A binary unrooted
tree with n leaves has n-3 internal edges and therefore 2(n-3) NNI neighbours.

## 5. Directional subtree views

For each directed edge (x,y), the view from x toward the component on the x side
stores a Sankoff vector conditional on the state at x. Views are memoized per
site pattern and computed only when needed. For an NNI around u-v, the four
incident subtree views are combined at u and v, then joined across the central
edge. The resulting local score requires O(k²) work per pattern for k states,
without traversing the entire tree for each candidate.

After an accepted NNI, a cached message is retained only if its directed edge
still exists and the component on its source side excludes both edited central
vertices. All other messages are discarded and recomputed lazily. This is the
path-local invalidation policy implemented by FastNNIProvider.

## 6. Search modes

- Hill climbing: score the moves of the current NNI neighbourhood in random
  order from the cached views, without applying or copying them, and apply the
  best improving move (ties broken at random) in place; with first-improvement
  the first improving move is applied and the scan stops there. Ends at a local
  optimum, where a full scan finds no improvement.
- Simulated annealing: draw one NNI move uniformly at random (random internal
  edge, one of its two swaps), score only that move from four cached views and
  apply it if delta <= 0, otherwise with probability exp(-delta/T). The tree is
  changed only on acceptance; nothing is copied. T is multiplied by the cooling
  rate after each step. By default both are calibrated on the start tree from
  a sample of random moves: T0 accepts the mean worsening with probability 0.2,
  and the cooling rate brings T down so that at the end of the budget the
  smallest sampled worsening is accepted with probability 0.001.
- Great deluge: draw and score one random NNI move in the same way and apply
  it if its score is <= the water level. The level starts at the start score
  plus the smallest sampled worsening and is lowered after every step by
  (level - best) / evaluations left until 70 % of the budget, i.e. steadily
  down to the best score found, which it reaches at 70 % of the budget
  (`finish_fraction`). For the remaining 30 % the level equals the best score:
  a greedy phase that accepts only moves not worse than the best tree. A fixed
  rain rate (absolute decrease per step) can be given instead. The earlier
  default (mean worsening, level reaching the best score only at the very end)
  accepted almost every move at first and left too little budget for the
  descent; on the 50/100-taxon benchmark sets it was clearly worse than
  annealing, the new default is nearly level with it.
- Both keep the best tree seen; it is copied lazily, only when the search
  leaves it by an accepted move that is not an improvement.

Each mode has a maximum evaluated-move budget and seeded random generator.
Random restarts use independently derived seeds; the best tree across restarts
is returned. One evaluation is one scored NNI move, and every mode stops
exactly at the budget (for hill climbing the last scan is then cut short; for
annealing and deluge the calibration sample is included in the count).

## 7. Exhaustive validation

The exhaustive generator inserts labelled taxa on every edge and removes duplicate
topologies using their canonical internal splits. The number of unrooted labelled
binary trees is (2n-5)!!. Exhaustive optimum scoring is guarded to at most eight
taxa and is intended only as a correctness oracle for small examples.

## 8. Parsimony bootstrap extension

For each replicate, alignment columns are sampled with replacement to create a
bootstrap alignment. A parsimony search is run on that alignment. Support for an
internal split is the percentage of replicate trees containing that split. The
extension measures split stability under site resampling; it does not by itself
prove that a split is biologically true.
