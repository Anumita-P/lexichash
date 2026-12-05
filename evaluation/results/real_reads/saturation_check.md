# Saturation check (evaluation/saturation_check.py; 500 cyclic masks, RandomState(1), no rc, forward-strand copies)

| Set | Class | Pairs | Max y = 32 | Masks with y = 32 | Mean of top 100 y |
|---|---|---|---|---|---|
| HiFi_w1 | true (theta >= 0.2) | 6399 | 1.000 | 217.5 | 31.89 |
| HiFi_w1 | weak overlap (0 < theta < 0.2) | 1648 | 1.000 | 68.1 | 24.88 |
| HiFi_w1 | no overlap (sample) | 20000 | 0.009 | 0.1 | 7.46 |
| ONT_w1 | true (theta >= 0.2) | 6710 | 0.873 | 5.1 | 12.99 |
| ONT_w1 | weak overlap (0 < theta < 0.2) | 1744 | 0.654 | 1.8 | 9.55 |
| ONT_w1 | no overlap (sample) | 20000 | 0.001 | 0.0 | 7.40 |
| NCTC1080 | true (theta >= 0.2) | 3857 | 0.357 | 0.6 | 10.46 |
| NCTC1080 | weak overlap (0 < theta < 0.2) | 1403 | 0.100 | 0.1 | 8.38 |
| NCTC1080 | no overlap (sample) | 20000 | 0.000 | 0.0 | 7.70 |
