> **Records only, not used in the paper (decision of 7 Dec 2026).** These numbers come from `evaluation/minhash_baseline.py`, which keeps the original LexicHash repository's MinHash pairing and scoring code but replaces its sketching step with our own vectorised version. Because that step is not the original code, the paper uses the official Mash (v2.3) as the MinHash-type baseline instead (`evaluation/baseline_mash.py`, results in `evaluation/results/baselines/`).

# MinHash against LexicHash on 41 NCTC data sets

No reverse complements; theta >= 0.2; mean over seeds per data set, then over data sets. MinHash: original pairing and scoring code with vectorised sketching (evaluation/minhash_baseline.py), 500 hash functions, k as listed. Pool `top_5n` has the size of the LexicHash `pipeline_a5` pool (5n pairs); `all_returned` is everything MinHash returns (more pairs for small k).

## Mean over data sets

| method | pool | AUPRC | AUROC | precision at n_true | pairs scored |
|---|---|---|---|---|---|
| LexicHash max-y (original) | pipeline_a5 | 0.776 | 0.967 | 0.787 | |
| LexicHash exp-decay (0.1, top 100) | pipeline_a5 | 0.899 | 0.968 | 0.870 | |
| LexicHash mean of top 100 | pipeline_a5 | 0.914 | 0.968 | 0.886 | |
| MinHash k=10 | top_5n | 0.738 | 0.903 | 0.732 | 5017 |
| MinHash k=10 | all_returned | 0.779 | 0.986 | 0.732 | 475245 |
| MinHash k=12 | top_5n | 0.920 | 0.978 | 0.886 | 5017 |
| MinHash k=12 | all_returned | 0.933 | 0.996 | 0.886 | 59994 |
| MinHash k=14 | top_5n | 0.919 | 0.981 | 0.876 | 4723 |
| MinHash k=14 | all_returned | 0.926 | 0.987 | 0.876 | 5774 |
| MinHash k=16 | top_5n | 0.882 | 0.963 | 0.855 | 4089 |
| MinHash k=16 | all_returned | 0.885 | 0.965 | 0.855 | 4235 |
| MinHash k=20 | top_5n | 0.725 | 0.882 | 0.753 | 3088 |
| MinHash k=20 | all_returned | 0.725 | 0.882 | 0.753 | 3089 |

## Paired difference in AUPRC, LexicHash minus MinHash (pool top_5n), over data sets

| LexicHash scorer | MinHash k | mean difference | 95 % interval | LexicHash better on |
|---|---|---|---|---|
| LexicHash max-y (original) | 10 | +0.037 | -0.015 to +0.089 | 25 of 41 |
| LexicHash max-y (original) | 12 | -0.145 | -0.180 to -0.112 | 1 of 41 |
| LexicHash max-y (original) | 14 | -0.143 | -0.175 to -0.115 | 1 of 41 |
| LexicHash max-y (original) | 16 | -0.106 | -0.138 to -0.075 | 4 of 41 |
| LexicHash max-y (original) | 20 | +0.050 | +0.010 to +0.091 | 29 of 41 |
| LexicHash exp-decay (0.1, top 100) | 10 | +0.161 | +0.120 to +0.203 | 35 of 41 |
| LexicHash exp-decay (0.1, top 100) | 12 | -0.022 | -0.041 to -0.002 | 14 of 41 |
| LexicHash exp-decay (0.1, top 100) | 14 | -0.020 | -0.036 to -0.004 | 7 of 41 |
| LexicHash exp-decay (0.1, top 100) | 16 | +0.017 | -0.001 to +0.036 | 31 of 41 |
| LexicHash exp-decay (0.1, top 100) | 20 | +0.174 | +0.142 to +0.208 | 40 of 41 |
| LexicHash mean of top 100 | 10 | +0.176 | +0.136 to +0.218 | 39 of 41 |
| LexicHash mean of top 100 | 12 | -0.006 | -0.026 to +0.014 | 23 of 41 |
| LexicHash mean of top 100 | 14 | -0.005 | -0.021 to +0.011 | 25 of 41 |
| LexicHash mean of top 100 | 16 | +0.033 | +0.014 to +0.052 | 33 of 41 |
| LexicHash mean of top 100 | 20 | +0.189 | +0.157 to +0.224 | 40 of 41 |

## Which k is best?

Best k per data set (pool top_5n, by AUPRC): k=10: 0 data sets, k=12: 23 data sets, k=14: 18 data sets, k=16: 0 data sets, k=20: 0 data sets.

Mean AUPRC with the best k chosen per data set using the ground truth (an optimistic oracle): 0.925. Mean AUPRC loss of a single fixed k against that oracle:

| fixed k | mean AUPRC | loss against the per-data-set oracle | worst data set (AUPRC) |
|---|---|---|---|
| 10 | 0.738 | 0.187 | 0.226 (NCTC4672) |
| 12 | 0.920 | 0.005 | 0.619 (NCTC4672) |
| 14 | 0.919 | 0.006 | 0.677 (NCTC4672) |
| 16 | 0.882 | 0.043 | 0.638 (NCTC4672) |
| 20 | 0.725 | 0.200 | 0.428 (NCTC4444) |
