# Retrieval workload by read type (batch 45)

Medians over the data sets of each type (ranges in brackets); certificate = number of data sets where it passes.

## Budget T = 5n (the pipeline's)

| type | sets | score | certificate passes | stop level | D/T | U(current)/T | across-mask dup | top-5 mask share | mask max/median |
|---|---|---|---|---|---|---|---|---|---|
| CLR | 41 | max y | 41 of 41 | 16 [14-24] | 1.06 [1.00-2.09] | 33.8 [10.8-72.0] | 0.82 | 0.021 | 2.66 |
| CLR | 41 | exp-decay 0.1, top 100 | 1 of 41 | 14 [14-14] | 3.04 [1.70-5.40] | 68.7 [23.6-126.5] | 0.76 | 0.023 | 2.77 |
| CLR | 41 | mean of top 100 | 0 of 41 | - | 3.04 [1.70-5.40] | 68.7 [23.6-126.5] | 0.76 | 0.023 | 2.77 |
| CLR | 41 | exp-decay 0.02, all masks | 0 of 41 | - | 3.04 [1.70-5.40] | 68.7 [23.6-126.5] | 0.76 | 0.023 | 2.77 |
| CLR | 41 | count of y >= 14 | 41 of 41 | 14 [14-14] | 3.04 [1.70-5.40] | 68.7 [23.6-126.5] | 0.76 | 0.023 | 2.77 |
| CLR | 41 | likelihood-style | 41 of 41 | 15 [14-20] | 1.54 [1.09-2.09] | 50.6 [23.6-86.5] | 0.83 | 0.021 | 2.66 |
| CLR_Pf | 1 | max y | 1 of 1 | 26 [26-26] | 1.07 [1.07-1.07] | 5.6 [5.6-5.6] | 0.24 | 0.261 | 125.38 |
| CLR_Pf | 1 | exp-decay 0.1, top 100 | 0 of 1 | - | 94.27 [94.27-94.27] | 278.9 [278.9-278.9] | 0.21 | 0.139 | 42.74 |
| CLR_Pf | 1 | mean of top 100 | 0 of 1 | - | 94.27 [94.27-94.27] | 278.9 [278.9-278.9] | 0.21 | 0.139 | 42.74 |
| CLR_Pf | 1 | exp-decay 0.02, all masks | 0 of 1 | - | 94.27 [94.27-94.27] | 278.9 [278.9-278.9] | 0.21 | 0.139 | 42.74 |
| CLR_Pf | 1 | count of y >= 14 | 1 of 1 | 14 [14-14] | 94.27 [94.27-94.27] | 278.9 [278.9-278.9] | 0.21 | 0.139 | 42.74 |
| CLR_Pf | 1 | likelihood-style | 1 of 1 | 22 [22-22] | 2.62 [2.62-2.62] | 16.8 [16.8-16.8] | 0.27 | 0.272 | 117.21 |
| HiFi | 6 | max y | 6 of 6 | 32 [32-32] | 2.64 [2.14-3.17] | 650.0 [620.4-690.1] | 0.99 | 0.011 | 1.26 |
| HiFi | 6 | exp-decay 0.1, top 100 | 6 of 6 | 32 [32-32] | 2.64 [2.14-3.17] | 650.0 [620.4-690.1] | 0.99 | 0.011 | 1.26 |
| HiFi | 6 | mean of top 100 | 6 of 6 | 32 [32-32] | 2.64 [2.14-3.17] | 650.0 [620.4-690.1] | 0.99 | 0.011 | 1.26 |
| HiFi | 6 | exp-decay 0.02, all masks | 6 of 6 | 32 [32-32] | 2.64 [2.14-3.17] | 650.0 [620.4-690.1] | 0.99 | 0.011 | 1.26 |
| HiFi | 6 | count of y >= 14 | 6 of 6 | 14 [14-14] | 15.33 [9.12-18.10] | 12712.7 [12122.3-13521.0] | 0.97 | 0.021 | 2.74 |
| HiFi | 6 | likelihood-style | 6 of 6 | 32 [32-32] | 2.64 [2.14-3.17] | 650.0 [620.4-690.1] | 0.99 | 0.011 | 1.26 |
| Nanopore | 6 | max y | 6 of 6 | 32 [32-32] | 1.79 [1.74-2.08] | 14.9 [14.5-16.6] | 0.88 | 0.018 | 2.03 |
| Nanopore | 6 | exp-decay 0.1, top 100 | 6 of 6 | 28 [27-28] | 1.98 [1.91-2.30] | 100.5 [91.3-113.4] | 0.91 | 0.018 | 2.06 |
| Nanopore | 6 | mean of top 100 | 6 of 6 | 15 [15-16] | 4.75 [4.02-5.49] | 733.4 [725.3-794.6] | 0.94 | 0.025 | 3.33 |
| Nanopore | 6 | exp-decay 0.02, all masks | 6 of 6 | 17 [17-18] | 3.04 [2.46-3.47] | 562.9 [538.2-577.9] | 0.95 | 0.023 | 2.95 |
| Nanopore | 6 | count of y >= 14 | 6 of 6 | 14 [14-14] | 8.93 [7.46-10.47] | 842.9 [826.5-948.3] | 0.91 | 0.025 | 3.14 |
| Nanopore | 6 | likelihood-style | 6 of 6 | 29 [29-29] | 1.93 [1.84-2.25] | 69.6 [67.6-78.0] | 0.90 | 0.018 | 2.05 |

## Budget T = n (for comparison)

| type | sets | score | certificate passes | stop level | D/T | U(current)/T | across-mask dup | top-5 mask share | mask max/median |
|---|---|---|---|---|---|---|---|---|---|
| CLR | 41 | max y | 41 of 41 | 32 [25-32] | 1.33 [1.00-2.65] | 3.1 [1.7-10.0] | 0.41 | 0.021 | 2.66 |
| CLR | 41 | exp-decay 0.1, top 100 | 41 of 41 | 21 [16-23] | 3.96 [2.89-7.54] | 90.0 [69.1-116.2] | 0.77 | 0.023 | 2.77 |
| CLR | 41 | mean of top 100 | 0 of 41 | - | 15.21 [8.51-27.02] | 343.6 [118.2-632.7] | 0.76 | 0.023 | 2.77 |
| CLR | 41 | exp-decay 0.02, all masks | 14 of 41 | 14 [14-15] | 15.16 [8.51-27.02] | 343.6 [118.2-527.4] | 0.76 | 0.023 | 2.77 |
| CLR | 41 | count of y >= 14 | 41 of 41 | 14 [14-14] | 15.21 [8.51-27.02] | 343.6 [118.2-632.7] | 0.76 | 0.023 | 2.77 |
| CLR | 41 | likelihood-style | 41 of 41 | 28 [21-29] | 2.03 [1.61-3.53] | 17.8 [11.4-26.7] | 0.54 | 0.021 | 2.66 |
| CLR_Pf | 1 | max y | 1 of 1 | 32 [32-32] | 1.25 [1.25-1.25] | 1.8 [1.8-1.8] | 0.21 | 0.261 | 125.38 |
| CLR_Pf | 1 | exp-decay 0.1, top 100 | 1 of 1 | 18 [18-18] | 47.88 [47.88-47.88] | 248.4 [248.4-248.4] | 0.23 | 0.139 | 42.74 |
| CLR_Pf | 1 | mean of top 100 | 0 of 1 | - | 471.37 [471.37-471.37] | 1394.3 [1394.3-1394.3] | 0.21 | 0.139 | 42.74 |
| CLR_Pf | 1 | exp-decay 0.02, all masks | 0 of 1 | - | 471.37 [471.37-471.37] | 1394.3 [1394.3-1394.3] | 0.21 | 0.139 | 42.74 |
| CLR_Pf | 1 | count of y >= 14 | 1 of 1 | 14 [14-14] | 471.37 [471.37-471.37] | 1394.3 [1394.3-1394.3] | 0.21 | 0.139 | 42.74 |
| CLR_Pf | 1 | likelihood-style | 1 of 1 | 28 [28-28] | 3.18 [3.18-3.18] | 14.6 [14.6-14.6] | 0.23 | 0.272 | 117.21 |
| HiFi | 6 | max y | 6 of 6 | 32 [32-32] | 13.19 [10.69-15.83] | 3249.9 [3101.8-3450.4] | 0.99 | 0.011 | 1.26 |
| HiFi | 6 | exp-decay 0.1, top 100 | 6 of 6 | 32 [32-32] | 13.19 [10.69-15.83] | 3249.9 [3101.8-3450.4] | 0.99 | 0.011 | 1.26 |
| HiFi | 6 | mean of top 100 | 6 of 6 | 32 [32-32] | 13.19 [10.69-15.83] | 3249.9 [3101.8-3450.4] | 0.99 | 0.011 | 1.26 |
| HiFi | 6 | exp-decay 0.02, all masks | 6 of 6 | 32 [32-32] | 13.19 [10.69-15.83] | 3249.9 [3101.8-3450.4] | 0.99 | 0.011 | 1.26 |
| HiFi | 6 | count of y >= 14 | 6 of 6 | 14 [14-14] | 76.67 [45.58-90.52] | 63563.4 [60611.6-67605.2] | 0.97 | 0.021 | 2.74 |
| HiFi | 6 | likelihood-style | 6 of 6 | 32 [32-32] | 13.19 [10.69-15.83] | 3249.9 [3101.8-3450.4] | 0.99 | 0.011 | 1.26 |
| Nanopore | 6 | max y | 6 of 6 | 32 [32-32] | 8.94 [8.71-10.40] | 74.4 [72.3-83.1] | 0.88 | 0.018 | 2.03 |
| Nanopore | 6 | exp-decay 0.1, top 100 | 6 of 6 | 32 [32-32] | 8.94 [8.71-10.40] | 74.4 [72.3-83.1] | 0.88 | 0.018 | 2.06 |
| Nanopore | 6 | mean of top 100 | 6 of 6 | 22 [22-22] | 11.65 [10.51-13.82] | 1430.8 [1394.9-1601.8] | 0.94 | 0.025 | 3.33 |
| Nanopore | 6 | exp-decay 0.02, all masks | 6 of 6 | 23 [23-24] | 11.07 [10.28-12.62] | 1177.8 [1046.5-1213.8] | 0.94 | 0.023 | 2.95 |
| Nanopore | 6 | count of y >= 14 | 6 of 6 | 14 [14-14] | 44.67 [37.29-52.36] | 4214.4 [4132.6-4741.5] | 0.91 | 0.025 | 3.14 |
| Nanopore | 6 | likelihood-style | 6 of 6 | 30 [30-30] | 9.39 [9.03-10.87] | 247.4 [240.4-276.9] | 0.90 | 0.018 | 2.05 |

## Where the pairs at the composition level come from (mean of top 100 stop level, or 14)

| type | sets | level (median) | small groups (< 10) | large, mostly overlapping pairs | large, low complexity or AT/GC-biased | large, repeat-like |
|---|---|---|---|---|---|---|
| CLR | 41 | 14 | 0.989 | 0.002 | 0.000 | 0.004 |
| CLR_Pf | 1 | 14 | 0.454 | 0.000 | 0.015 | 0.530 |
| HiFi | 6 | 32 | 0.394 | 0.575 | 0.000 | 0.015 |
| Nanopore | 6 | 15 | 0.913 | 0.052 | 0.000 | 0.035 |

## Null-pair level: model prediction against observation

Model (Section 6.1 of the log; a prediction, not a result): |D_null(d)| ~ n at d ~ log4(n m L / 2). Observed: the deepest level at which at least n null (false) keys reach that level in some mask.

| type | sets | model level (median) | observed level (median) | observed range | share of those null keys with a recorded overlap (theta < 0.2) |
|---|---|---|---|---|---|
| CLR | 41 | 15.8 | 19.0 | 16-30 | 0.52 |
| CLR_Pf | 1 | 16.8 | 31.0 | 31-31 | 0.41 |
| HiFi | 6 | 15.5 | 32.0 | 32-32 | 0.25 |
| Nanopore | 6 | 15.6 | 32.0 | 32-32 | 0.49 |

Reproduction check: largest |AUPRC difference| between these regenerated seed-1 sketches and the stored seed-1 all-pairs results, over data sets with stored results: 3.3e-16.
