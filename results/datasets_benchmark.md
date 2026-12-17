# Benchmark on simulated datasets

Run 2026-12-17 09:34, x86_64, Python 3.10.12. Start tree: random-order stepwise addition; 3 independent runs per mode (seeds 1..3), budget 10000 NNI evaluations per run.
'Runs at best' counts runs reaching the best score found by any mode on that dataset. RF is the raw Robinson-Foulds count to the generating tree.

| Dataset | Mode | Best score | Mean score | True-tree score | Runs at best | Min RF | Mean RF | Mean evals | Mean moves/s | Mean time (s) |
|---|---|---|---|---|---|---|---|---|---|---|
| sim_t20_s2500_bl0p05_seed1 | hill | 4623 | 4623.0 | 4623 | 3/3 | 0 | 0.0 | 79 | 4924 | 0.12 |
| sim_t20_s2500_bl0p05_seed1 | annealing | 4623 | 4623.0 | 4623 | 3/3 | 0 | 0.0 | 10000 | 6021 | 1.76 |
| sim_t20_s2500_bl0p05_seed1 | great-deluge | 4623 | 4623.0 | 4623 | 3/3 | 0 | 0.0 | 10000 | 7954 | 1.36 |
| sim_t20_s2500_bl0p15_seed1 | hill | 9170 | 9170.0 | 9186 | 3/3 | 2 | 2.0 | 79 | 3955 | 0.15 |
| sim_t20_s2500_bl0p15_seed1 | annealing | 9170 | 9170.0 | 9186 | 3/3 | 2 | 2.0 | 10000 | 4275 | 2.47 |
| sim_t20_s2500_bl0p15_seed1 | great-deluge | 9170 | 9170.0 | 9186 | 3/3 | 2 | 2.0 | 10000 | 5401 | 1.99 |
| sim_t50_s2500_bl0p05_seed1 | hill | 10506 | 10507.3 | 10510 | 1/3 | 2 | 3.3 | 345 | 4790 | 0.92 |
| sim_t50_s2500_bl0p05_seed1 | annealing | 10506 | 10506.0 | 10510 | 3/3 | 6 | 6.0 | 10000 | 3394 | 3.81 |
| sim_t50_s2500_bl0p05_seed1 | great-deluge | 10506 | 10506.7 | 10510 | 2/3 | 4 | 5.3 | 10000 | 4364 | 3.18 |
| sim_t50_s2500_bl0p15_seed1 | hill | 21648 | 21661.7 | 21720 | 0/3 | 14 | 14.7 | 658 | 2501 | 1.96 |
| sim_t50_s2500_bl0p15_seed1 | annealing | 21637 | 21637.0 | 21720 | 3/3 | 10 | 10.0 | 10000 | 1863 | 7.05 |
| sim_t50_s2500_bl0p15_seed1 | great-deluge | 21637 | 21637.0 | 21720 | 3/3 | 10 | 10.0 | 10000 | 2096 | 6.53 |
| sim_t100_s2500_bl0p05_seed1 | hill | 19689 | 19689.0 | 19742 | 0/3 | 18 | 19.3 | 1229 | 2864 | 5.91 |
| sim_t100_s2500_bl0p05_seed1 | annealing | 19686 | 19687.0 | 19742 | 2/3 | 14 | 16.0 | 10000 | 1440 | 12.23 |
| sim_t100_s2500_bl0p05_seed1 | great-deluge | 19686 | 19688.0 | 19742 | 1/3 | 16 | 17.3 | 10000 | 1879 | 10.89 |
| sim_t100_s2500_bl0p15_seed1 | hill | 41813 | 41816.7 | 42126 | 0/3 | 32 | 33.3 | 2328 | 2672 | 7.10 |
| sim_t100_s2500_bl0p15_seed1 | annealing | 41779 | 41779.0 | 42126 | 3/3 | 28 | 29.3 | 10000 | 1419 | 13.08 |
| sim_t100_s2500_bl0p15_seed1 | great-deluge | 41779 | 41781.7 | 42126 | 2/3 | 28 | 28.7 | 10000 | 1336 | 13.67 |
