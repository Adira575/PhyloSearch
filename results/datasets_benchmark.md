# Benchmark on simulated datasets

Run 2026-12-23 07:43, x86_64, Python 3.12.16. Start tree: random-order stepwise addition; 3 independent runs per mode (seeds 1..3), budget 10000 NNI evaluations per run. All single runs with every measured value are in `datasets_benchmark.csv`.

## How often is the best score found?

Runs that reach the best score known for their dataset (found by any mode here, not proven optimal). Higher is better.

| Taxa | Branch | Hill climbing (1 descent) | Hill climbing (restarts) | Annealing | Great deluge |
| --- | --- | --- | --- | --- | --- |
| 20 | 0.05 | 11/12 | 12/12 | 12/12 | 11/12 |
| 20 | 0.15 | 12/12 | 12/12 | 12/12 | 12/12 |
| 50 | 0.05 | 5/12 | 11/12 | 11/12 | 10/12 |
| 50 | 0.15 | 7/12 | 12/12 | 11/12 | 9/12 |
| 100 | 0.05 | 5/12 | 9/12 | 9/12 | 5/12 |
| 100 | 0.15 | 4/12 | 7/12 | 9/12 | 4/12 |

## How far off is a run on average?

Mean parsimony steps above that best score. 0 is best.

| Taxa | Branch | Hill climbing (1 descent) | Hill climbing (restarts) | Annealing | Great deluge |
| --- | --- | --- | --- | --- | --- |
| 20 | 0.05 | +0.8 | +0.0 | +0.0 | +0.8 |
| 20 | 0.15 | +0.0 | +0.0 | +0.0 | +0.0 |
| 50 | 0.05 | +4.4 | +0.2 | +0.2 | +0.3 |
| 50 | 0.15 | +14.0 | +0.0 | +0.5 | +4.8 |
| 100 | 0.05 | +22.6 | +0.8 | +2.3 | +22.8 |
| 100 | 0.15 | +28.3 | +7.5 | +5.9 | +17.4 |

## How close is the tree to the true tree?

Mean Robinson-Foulds distance to the generating tree: number of splits present in only one of the two trees. 0 means identical, the maximum is 2(n-3).

| Taxa | Branch | Hill climbing (1 descent) | Hill climbing (restarts) | Annealing | Great deluge |
| --- | --- | --- | --- | --- | --- |
| 20 | 0.05 | 1.3 | 1.0 | 1.0 | 1.3 |
| 20 | 0.15 | 3.5 | 3.5 | 3.5 | 3.5 |
| 50 | 0.05 | 5.0 | 4.7 | 4.7 | 4.7 |
| 50 | 0.15 | 12.5 | 10.7 | 10.8 | 11.2 |
| 100 | 0.05 | 16.7 | 16.0 | 15.0 | 17.0 |
| 100 | 0.15 | 26.7 | 25.3 | 24.2 | 25.8 |

## How long does a run take?

Mean seconds per run including the start tree. A single hill climbing descent stops at its first local optimum, all other modes use the whole budget. With restarts, most of the time goes into new start trees.

| Taxa | Branch | Hill climbing (1 descent) | Hill climbing (restarts) | Annealing | Great deluge |
| --- | --- | --- | --- | --- | --- |
| 20 | 0.05 | 0.1 | 17.1 | 1.7 | 1.2 |
| 20 | 0.15 | 0.1 | 15.9 | 2.2 | 1.7 |
| 50 | 0.05 | 0.8 | 19.0 | 3.4 | 2.9 |
| 50 | 0.15 | 1.0 | 16.9 | 3.8 | 3.4 |
| 100 | 0.05 | 3.9 | 23.6 | 7.3 | 6.9 |
| 100 | 0.15 | 4.5 | 20.1 | 7.8 | 8.0 |

## Every dataset

Each mode cell: mean steps above the best score (runs that reached it).

| Taxa | Branch | Seed | Best score | True tree score | Hill climbing (1 descent) | Hill climbing (restarts) | Annealing | Great deluge |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 20 | 0.05 | 1 | 4623 | 4623 | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) |
| 20 | 0.05 | 2 | 3906 | 3906 | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) |
| 20 | 0.05 | 3 | 3690 | 3690 | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) |
| 20 | 0.05 | 4 | 4455 | 4458 | +3.0 (2/3) | +0.0 (3/3) | +0.0 (3/3) | +3.0 (2/3) |
| 20 | 0.15 | 1 | 9170 | 9186 | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) |
| 20 | 0.15 | 2 | 8424 | 8431 | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) |
| 20 | 0.15 | 3 | 7874 | 7874 | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) |
| 20 | 0.15 | 4 | 8932 | 8972 | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) |
| 50 | 0.05 | 1 | 10506 | 10510 | +1.3 (1/3) | +0.0 (3/3) | +0.0 (3/3) | +0.7 (2/3) |
| 50 | 0.05 | 2 | 9606 | 9621 | +7.7 (2/3) | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) |
| 50 | 0.05 | 3 | 11342 | 11342 | +3.3 (2/3) | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) |
| 50 | 0.05 | 4 | 10412 | 10436 | +5.3 (0/3) | +0.7 (2/3) | +0.7 (2/3) | +0.7 (2/3) |
| 50 | 0.15 | 1 | 21637 | 21720 | +24.7 (0/3) | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) |
| 50 | 0.15 | 2 | 19579 | 19639 | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) |
| 50 | 0.15 | 3 | 23268 | 23315 | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) | +4.3 (1/3) |
| 50 | 0.15 | 4 | 21474 | 21568 | +31.3 (1/3) | +0.0 (3/3) | +2.0 (2/3) | +15.0 (2/3) |
| 100 | 0.05 | 1 | 19686 | 19742 | +3.0 (0/3) | +3.0 (0/3) | +1.0 (2/3) | +2.0 (1/3) |
| 100 | 0.05 | 2 | 19587 | 19609 | +0.0 (3/3) | +0.0 (3/3) | +2.7 (2/3) | +19.7 (1/3) |
| 100 | 0.05 | 3 | 22687 | 22719 | +78.7 (1/3) | +0.0 (3/3) | +5.7 (2/3) | +65.0 (2/3) |
| 100 | 0.05 | 4 | 21482 | 21497 | +8.7 (1/3) | +0.0 (3/3) | +0.0 (3/3) | +4.3 (1/3) |
| 100 | 0.15 | 1 | 41779 | 42126 | +37.7 (0/3) | +11.3 (2/3) | +0.0 (3/3) | +2.7 (2/3) |
| 100 | 0.15 | 2 | 40764 | 40855 | +49.3 (0/3) | +17.0 (0/3) | +6.7 (2/3) | +39.3 (0/3) |
| 100 | 0.15 | 3 | 45608 | 45843 | +26.3 (1/3) | +1.7 (2/3) | +17.0 (1/3) | +16.7 (1/3) |
| 100 | 0.15 | 4 | 44706 | 44865 | +0.0 (3/3) | +0.0 (3/3) | +0.0 (3/3) | +11.0 (1/3) |
