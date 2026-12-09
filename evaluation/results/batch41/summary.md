# The authors' top-x rule against our scores (batch 41)

41 NCTC data sets, mask seeds 1-3 averaged per set, no reverse complements, theta >= 0.2. The authors' rule (LexicHash supplement, Section B) is the mean of the top 2 match lengths at 100 masks and of the top 4 at 500. Written by `evaluation/supp_topx_summary.py`.

## 100 masks, alpha-5 pool

| Scorer | Mean AUPRC |
|---|---|
| max-y (original score) | 0.691 |
| mean of top 2 **(authors' rule)** | 0.749 |
| mean of top 3 | 0.770 |
| mean of top 4 | 0.780 |
| mean of top 8 | 0.795 |
| mean of top 100 (ours) | 0.770 |
| exp-decay 0.1, top 100 (ours) | 0.796 |

| Difference (paired over data sets) | Mean | 95 % interval | Better on |
|---|---|---|---|
| exp-decay 0.1, top 100 (ours) minus authors' rule | +0.047 | +0.040 to +0.054 | 41 of 41 |
| mean of top 100 (ours) minus authors' rule | +0.021 | +0.012 to +0.031 | 32 of 41 |
| authors' rule minus max-y | +0.058 | +0.051 to +0.066 | 41 of 41 |

## 100 masks, all pairs

| Scorer | Mean AUPRC |
|---|---|
| max-y (original score) | 0.716 |
| mean of top 2 **(authors' rule)** | 0.793 |
| mean of top 3 | 0.821 |
| mean of top 4 | 0.835 |
| mean of top 8 | 0.849 |
| mean of top 100 (ours) | 0.612 |
| exp-decay 0.1, top 100 (ours) | 0.853 |

| Difference (paired over data sets) | Mean | 95 % interval | Better on |
|---|---|---|---|
| exp-decay 0.1, top 100 (ours) minus authors' rule | +0.061 | +0.053 to +0.070 | 41 of 41 |
| mean of top 100 (ours) minus authors' rule | -0.181 | -0.208 to -0.154 | 0 of 41 |
| authors' rule minus max-y | +0.077 | +0.070 to +0.085 | 41 of 41 |

## 500 masks, alpha-5 pool

| Scorer | Mean AUPRC |
|---|---|
| max-y (original score) | 0.776 |
| mean of top 2 | 0.826 |
| mean of top 3 | 0.850 |
| mean of top 4 **(authors' rule)** | 0.864 |
| mean of top 8 | 0.889 |
| mean of top 100 (ours) | 0.914 |
| exp-decay 0.1, top 100 (ours) | 0.899 |

| Difference (paired over data sets) | Mean | 95 % interval | Better on |
|---|---|---|---|
| exp-decay 0.1, top 100 (ours) minus authors' rule | +0.035 | +0.030 to +0.041 | 41 of 41 |
| mean of top 100 (ours) minus authors' rule | +0.051 | +0.044 to +0.058 | 41 of 41 |
| authors' rule minus max-y | +0.088 | +0.075 to +0.103 | 41 of 41 |

## 500 masks, all pairs

| Scorer | Mean AUPRC |
|---|---|
| max-y (original score) | 0.799 |
| mean of top 2 | 0.857 |
| mean of top 3 | 0.884 |
| mean of top 4 **(authors' rule)** | 0.900 |
| mean of top 8 | 0.929 |
| mean of top 100 (ours) | 0.939 |
| exp-decay 0.1, top 100 (ours) | 0.941 |

| Difference (paired over data sets) | Mean | 95 % interval | Better on |
|---|---|---|---|
| exp-decay 0.1, top 100 (ours) minus authors' rule | +0.041 | +0.035 to +0.047 | 41 of 41 |
| mean of top 100 (ours) minus authors' rule | +0.039 | +0.027 to +0.050 | 36 of 41 |
| authors' rule minus max-y | +0.101 | +0.086 to +0.120 | 41 of 41 |

## Check against the earlier runs

- 500 masks: 246 values compared with `evaluation/results/nctc41_aqua/runs`; largest absolute difference 3.3e-16.
- 100 masks: 246 values compared with `evaluation/results/baselines/lexichash_100masks`; largest absolute difference 2.2e-16.
