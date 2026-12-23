# Weekly meeting log

Two-person group (Adira575, FlxLfr). Record meetings as they happen; do not
reconstruct attendance, decisions or work after the fact.

| Date             | Attendees      | Tutor meeting? | Work demonstrated | Decisions                                                                                                                                                                                                                                                                                                                        | Next actions (owner, due)                                                                                                              |
| ---------------- | -------------- | -------------- | ----------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------------------------- |
| 2026-12-02 (Wed) | All three      | Yes            |                   | Feedback: build simulated datasets with a known true tree for the benchmarks                                                                                                                                                                                                                                                     | Simulated benchmark datasets (FlxLfr); done 2026-12-17, commits eabecb0, 2dd9e2d                                                       |
| 2026-12-17 (Thu) | Banu and Felix | Yes            |                   | Great deluge underperforms on many taxa (0/3 runs at best score on t100); General feedback: "Try other seeds for benchmarking"                                                                                                                                                                                                   | Fix great-deluge schedule (FlxLfr; done 2026-12-17, 7dc0c72); benchmark with different seeds (FlxLfr; done 2026-12-23, bfcd38a)        |
| 2026-12-23 (Wed) | Banu and Felix | Yes            |                   | Great deluge fix confirmed; only our best search has to be compared with the established tools in the end, so we focus on improving one implementation (simulated annealing); the current benchmark runs serve as the baseline for the new simulated annealing implementation; extension is subtree pruning and regrafting (SPR) | Improve simulated annealing and compare it with the current runs (shared); implement SPR (shared); benchmark on real datasets (FlxLfr) |

## Who does what

"Planned" is the agreed split. "Actually done" is filled in from the git history and this log, with commit references, before the hand-in.

| Area | Planned | Actually done (commits) |
|---|---|---|
| Core code: parsing, patterns, Newick, Sankoff/Fitch, starting trees, NNI, views | Adira575 | |
| Search modes (hill climbing, annealing, great deluge) and restarts | shared | |
| Review, tests and validation (exhaustive checks up to 8 taxa) | FlxLfr | |
| Benchmarks against MPBoot and TNT | FlxLfr | |
| Extension (subtree pruning and regrafting, SPR) | shared | |
| Report, presentation and this log | shared | |

Both members should be able to explain every part of the tool, as required by
the course project organization document.
