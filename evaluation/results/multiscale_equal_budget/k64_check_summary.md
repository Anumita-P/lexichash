# Scale above 32 at equal budget (Python sketches, all pairs scored), 8 NCTC data sets, 2 mask seeds

Data sets: NCTC1080, NCTC129, NCTC2366, NCTC3750, NCTC4450, NCTC5050, NCTC74, NCTC92. 500 masks per configuration; scorers as in `multiscale_equal_budget.py`.

Share of true pairs with at least one mask whose match length exceeds 32 (scale 64, 500 masks): NCTC1080 0.30, NCTC129 0.14, NCTC2366 0.37, NCTC3750 0.31, NCTC4450 0.35, NCTC5050 0.18, NCTC74 0.19, NCTC92 0.23 (mean 0.26).

| configuration | expdecay | maxy | mean100 |
|---|---|---|---|
| 250@64+250@32 | 0.9292 | 0.8154 | 0.8814 |
| single K=32 (500 masks) | 0.9422 | 0.7960 | 0.9347 |
| single K=64 (500 masks) | 0.9401 | 0.8113 | 0.9374 |

Paired difference to single K=32 (mean over the 8 data sets, number of data sets that improve):

| configuration | scorer | difference | better on | range |
|---|---|---|---|---|
| single K=64 (500 masks) | expdecay | -0.0020 | 4 of 8 | -0.0118 to +0.0045 |
| single K=64 (500 masks) | mean100 | +0.0028 | 7 of 8 | -0.0012 to +0.0083 |
| single K=64 (500 masks) | maxy | +0.0152 | 8 of 8 | +0.0052 to +0.0345 |
| 250@64+250@32 | expdecay | -0.0129 | 0 of 8 | -0.0247 to -0.0044 |
| 250@64+250@32 | mean100 | -0.0533 | 0 of 8 | -0.0822 to -0.0358 |
| 250@64+250@32 | maxy | +0.0193 | 8 of 8 | +0.0067 to +0.0371 |
