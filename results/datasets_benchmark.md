# Benchmark on simulated datasets

Run 2026-12-17 09:08, x86_64, Python 3.10.12. Start tree: random-order stepwise addition; 3 independent runs per mode (seeds 1..3), budget 10000 NNI evaluations per run.
'Runs at best' counts runs reaching the best score found by any mode on that dataset. RF is the raw Robinson-Foulds count to the generating tree.

| Dataset | Mode | Best score | Mean score | True-tree score | Runs at best | Min RF | Mean RF | Mean evals | Mean moves/s | Mean time (s) |
|---|---|---|---|---|---|---|---|---|---|---|
| sim_t20_s2500_bl0p05_seed1 | hill | 4623 | 4623.0 | 4623 | 3/3 | 0 | 0.0 | 79 | 5224 | 0.12 |
| sim_t20_s2500_bl0p05_seed1 | annealing | 4623 | 4623.0 | 4623 | 3/3 | 0 | 0.0 | 10000 | 5485 | 1.93 |
| sim_t20_s2500_bl0p05_seed1 | great-deluge | 4623 | 4623.0 | 4623 | 3/3 | 0 | 0.0 | 10000 | 5279 | 2.00 |
| sim_t20_s2500_bl0p15_seed1 | hill | 9170 | 9170.0 | 9186 | 3/3 | 2 | 2.0 | 79 | 3668 | 0.17 |
| sim_t20_s2500_bl0p15_seed1 | annealing | 9170 | 9170.0 | 9186 | 3/3 | 2 | 2.0 | 10000 | 3918 | 2.70 |
| sim_t20_s2500_bl0p15_seed1 | great-deluge | 9170 | 9170.0 | 9186 | 3/3 | 2 | 2.0 | 10000 | 3601 | 2.92 |
| sim_t50_s2500_bl0p05_seed1 | hill | 10506 | 10507.3 | 10510 | 1/3 | 2 | 3.3 | 345 | 4352 | 1.04 |
| sim_t50_s2500_bl0p05_seed1 | annealing | 10506 | 10506.0 | 10510 | 3/3 | 6 | 6.0 | 10000 | 3019 | 4.28 |
| sim_t50_s2500_bl0p05_seed1 | great-deluge | 10506 | 10506.7 | 10510 | 2/3 | 2 | 4.7 | 10000 | 2919 | 4.40 |
| sim_t50_s2500_bl0p15_seed1 | hill | 21648 | 21661.7 | 21720 | 0/3 | 14 | 14.7 | 658 | 3614 | 1.31 |
| sim_t50_s2500_bl0p15_seed1 | annealing | 21637 | 21637.0 | 21720 | 3/3 | 10 | 10.0 | 10000 | 2665 | 4.91 |
| sim_t50_s2500_bl0p15_seed1 | great-deluge | 21637 | 21647.7 | 21720 | 2/3 | 8 | 9.3 | 10000 | 2348 | 5.49 |
| sim_t100_s2500_bl0p05_seed1 | hill | 19689 | 19689.0 | 19742 | 0/3 | 18 | 19.3 | 1229 | 3781 | 4.34 |
| sim_t100_s2500_bl0p05_seed1 | annealing | 19686 | 19687.0 | 19742 | 2/3 | 14 | 16.0 | 10000 | 2099 | 8.29 |
| sim_t100_s2500_bl0p05_seed1 | great-deluge | 19686 | 19708.7 | 19742 | 1/3 | 16 | 20.7 | 10000 | 1973 | 8.67 |
| sim_t100_s2500_bl0p15_seed1 | hill | 41813 | 41816.7 | 42126 | 0/3 | 32 | 33.3 | 2328 | 3930 | 4.73 |
| sim_t100_s2500_bl0p15_seed1 | annealing | 41779 | 41779.0 | 42126 | 3/3 | 28 | 29.3 | 10000 | 2062 | 8.90 |
| sim_t100_s2500_bl0p15_seed1 | great-deluge | 41808 | 41856.7 | 42126 | 0/3 | 30 | 32.0 | 10000 | 1576 | 10.34 |
