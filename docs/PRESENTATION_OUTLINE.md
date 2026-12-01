# 20-minute presentation outline

The course presentation format is 20 minutes plus questions. Replace every
bracketed item with actual team information and measured results.

1. **Task and competitors (2–3 min)**
   - Maximum-parsimony tree search problem
   - Sankoff/Fitch score, NNI neighbourhood
   - MPBoot and TNT as comparison tools
   - Study questions: score quality, runtime and restart robustness

2. **Step-by-step implementation (about 6 min)**
   - Architecture and input/output
   - Site pattern compression and tree representation
   - Sankoff recurrence and hand-checkable four-taxon example
   - Stepwise addition and neighbour joining
   - NNI apply/undo and five-taxon neighbourhood
   - Directional views and local score formula
   - Three search modes and the extension
   - Show tests and meaningful commits

3. **Experimental study (about 6 min)**
   - Dataset provenance and simulator parameters
   - Hardware, versions, seeds and stopping budgets
   - Score-versus-time and score-versus-moves plots
   - Restart success fraction, RF distance, moves/second and memory
   - Full Sankoff versus directional views
   - MPBoot/TNT comparison

4. **Outcome and discussion (about 4 min)**
   - Where the tool performs well and where it loses
   - Explain differences using algorithms and engineering
   - Limitations and future improvements

5. **Who did what (about 1 min)**
   - Actual five-member contribution table
   - All members should be prepared to explain every component

## Questions to prepare for

- Derive the Sankoff recurrence and explain the leaf initialization.
- Why is Fitch the unit-cost special case?
- Why does an unrooted binary n-taxon tree have 2(n-3) NNI neighbours?
- Explain why the four directional views are sufficient for local NNI scoring.
- How are cache entries classified as affected after a move?
- Compare hill climbing, simulated annealing and great deluge.
- What is the distinction between RF distance to a simulated true tree and
  RF distance to a competitor's inferred tree?
- What did the team verify or change in AI-assisted code?
