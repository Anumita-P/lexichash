# Baselines on the 41 NCTC data sets

Same reads and DALIGNER truth (same-strand overlaps only), theta >= 0.2, all C(n, 2) pairs (unscored = 0), no reverse complements anywhere. Pools: `all_pairs`, and `top_5n` = the 5n best-scored pairs (for LexicHash the `pipeline_a5` candidate pool). Sketch = masks / hash functions per read. Data sets: 41. Produced by evaluation/baseline_summary.py.

## Mean over data sets, pool all_pairs

| method | sketch | AUPRC | AUROC | precision at n_true | data sets |
|---|---|---|---|---|---|
| minimap2 ava-pb (score: overlap fraction) |  | 0.990 | 0.997 | 0.976 | 41 |
| minimap2 ava-ont (score: overlap fraction) |  | 0.974 | 0.989 | 0.965 | 41 |
| minimap2 ava-pb (score: matching bases) |  | 0.970 | 0.997 | 0.913 | 41 |
| minimap2 ava-ont (score: matching bases) |  | 0.956 | 0.989 | 0.911 | 41 |
| LexicHash, ours: exp-decay (0.1, top 100) | 100 | 0.853 | 0.981 | 0.823 | 41 |
| LexicHash, ours: exp-decay (0.02, all masks) | 100 | 0.779 | 0.962 | 0.748 | 41 |
| Mash 2.3, k=12 | 100 | 0.746 | 0.963 | 0.743 | 41 |
| LexicHash, ours: count of y >= 14 | 100 | 0.742 | 0.930 | 0.734 | 41 |
| MinHash, original (authors' Python), k=12 | 100 | 0.733 | 0.918 | 0.702 | 41 |
| LexicHash, ours: max-y (original score, C++) | 100 | 0.716 | 0.977 | 0.744 | 41 |
| Mash 2.3, k=14 | 100 | 0.715 | 0.932 | 0.715 | 41 |
| MinHash, original (authors' Python), k=13 | 100 | 0.714 | 0.881 | 0.740 | 41 |
| LexicHash, original (authors' Python): max-y | 100 | 0.704 | 0.930 | 0.744 | 41 |
| MinHash, original (authors' Python), k=11 | 100 | 0.676 | 0.947 | 0.643 | 41 |
| Mash 2.3, k=16 | 100 | 0.674 | 0.883 | 0.717 | 41 |
| MinHash, original (authors' Python), k=14 | 100 | 0.654 | 0.843 | 0.686 | 41 |
| LexicHash, ours: mean of top 100 | 100 | 0.612 | 0.927 | 0.591 | 41 |
| MinHash, original (authors' Python), k=15 | 100 | 0.583 | 0.804 | 0.609 | 41 |
| MinHash, original (authors' Python), k=16 | 100 | 0.505 | 0.762 | 0.526 | 41 |
| MinHash, original (authors' Python), k=10 | 100 | 0.503 | 0.950 | 0.502 | 41 |
| Mash 2.3, k=21 | 100 | 0.431 | 0.738 | 0.479 | 41 |
| MinHash, original (authors' Python), k=9 | 100 | 0.208 | 0.903 | 0.266 | 41 |
| MinHash, original (authors' Python), k=8 | 100 | 0.038 | 0.790 | 0.076 | 41 |
| MinHash, original (authors' Python), k=7 | 100 | 0.011 | 0.638 | 0.018 | 41 |
| LexicHash, ours: exp-decay (0.02, all masks) | 500 | 0.950 | 0.996 | 0.897 | 41 |
| Mash 2.3, k=12 | 500 | 0.947 | 0.998 | 0.904 | 41 |
| LexicHash, ours: exp-decay (0.1, top 100) | 500 | 0.941 | 0.998 | 0.878 | 41 |
| LexicHash, ours: mean of top 100 | 500 | 0.939 | 0.994 | 0.896 | 41 |
| LexicHash, ours: count of y >= 14 | 500 | 0.932 | 0.993 | 0.884 | 41 |
| Mash 2.3, k=14 | 500 | 0.929 | 0.995 | 0.885 | 41 |
| Mash 2.3, k=16 | 500 | 0.906 | 0.986 | 0.866 | 41 |
| LexicHash, ours: max-y (original score, C++) | 500 | 0.799 | 0.997 | 0.787 | 41 |
| LexicHash, original (authors' Python): max-y | 500 | 0.797 | 0.993 | 0.784 | 41 |
| Mash 2.3, k=21 | 500 | 0.780 | 0.925 | 0.791 | 41 |
| Mash 2.3, k=12 | 1000 | 0.963 | 0.999 | 0.915 | 41 |
| Mash 2.3, k=14 | 1000 | 0.952 | 0.999 | 0.898 | 41 |
| Mash 2.3, k=16 | 1000 | 0.937 | 0.995 | 0.883 | 41 |
| Mash 2.3, k=21 | 1000 | 0.856 | 0.963 | 0.830 | 41 |

## Mean over data sets, pool top_5n

| method | sketch | AUPRC | AUROC | precision at n_true | data sets |
|---|---|---|---|---|---|
| minimap2 ava-pb (score: overlap fraction) |  | 0.990 | 0.997 | 0.976 | 41 |
| minimap2 ava-ont (score: overlap fraction) |  | 0.974 | 0.989 | 0.965 | 41 |
| minimap2 ava-pb (score: matching bases) |  | 0.969 | 0.996 | 0.913 | 41 |
| minimap2 ava-ont (score: matching bases) |  | 0.955 | 0.988 | 0.911 | 41 |
| LexicHash, ours: exp-decay (0.1, top 100) | 100 | 0.796 | 0.917 | 0.805 | 41 |
| LexicHash, ours: exp-decay (0.02, all masks) | 100 | 0.794 | 0.917 | 0.787 | 41 |
| LexicHash, ours: mean of top 100 | 100 | 0.770 | 0.917 | 0.755 | 41 |
| LexicHash, ours: count of y >= 14 | 100 | 0.738 | 0.917 | 0.736 | 41 |
| Mash 2.3, k=12 | 100 | 0.733 | 0.903 | 0.743 | 41 |
| MinHash, original (authors' Python), k=13 | 100 | 0.714 | 0.881 | 0.740 | 41 |
| MinHash, original (authors' Python), k=12 | 100 | 0.710 | 0.892 | 0.702 | 41 |
| Mash 2.3, k=14 | 100 | 0.698 | 0.892 | 0.715 | 41 |
| LexicHash, original (authors' Python): max-y | 100 | 0.693 | 0.916 | 0.744 | 41 |
| LexicHash, ours: max-y (original score, C++) | 100 | 0.691 | 0.917 | 0.744 | 41 |
| Mash 2.3, k=16 | 100 | 0.673 | 0.882 | 0.717 | 41 |
| MinHash, original (authors' Python), k=14 | 100 | 0.654 | 0.843 | 0.686 | 41 |
| MinHash, original (authors' Python), k=11 | 100 | 0.632 | 0.857 | 0.643 | 41 |
| MinHash, original (authors' Python), k=15 | 100 | 0.583 | 0.804 | 0.609 | 41 |
| MinHash, original (authors' Python), k=16 | 100 | 0.505 | 0.762 | 0.526 | 41 |
| MinHash, original (authors' Python), k=10 | 100 | 0.448 | 0.786 | 0.502 | 41 |
| Mash 2.3, k=21 | 100 | 0.431 | 0.738 | 0.479 | 41 |
| MinHash, original (authors' Python), k=9 | 100 | 0.160 | 0.660 | 0.266 | 41 |
| MinHash, original (authors' Python), k=8 | 100 | 0.019 | 0.547 | 0.076 | 41 |
| MinHash, original (authors' Python), k=7 | 100 | 0.007 | 0.508 | 0.018 | 41 |
| Mash 2.3, k=12 | 500 | 0.942 | 0.987 | 0.904 | 41 |
| Mash 2.3, k=14 | 500 | 0.923 | 0.982 | 0.885 | 41 |
| LexicHash, ours: mean of top 100 | 500 | 0.914 | 0.968 | 0.886 | 41 |
| LexicHash, ours: exp-decay (0.02, all masks) | 500 | 0.912 | 0.968 | 0.884 | 41 |
| LexicHash, ours: count of y >= 14 | 500 | 0.902 | 0.968 | 0.873 | 41 |
| LexicHash, ours: exp-decay (0.1, top 100) | 500 | 0.899 | 0.968 | 0.870 | 41 |
| Mash 2.3, k=16 | 500 | 0.898 | 0.975 | 0.866 | 41 |
| Mash 2.3, k=21 | 500 | 0.778 | 0.923 | 0.791 | 41 |
| LexicHash, ours: max-y (original score, C++) | 500 | 0.776 | 0.967 | 0.787 | 41 |
| LexicHash, original (authors' Python): max-y | 500 | 0.775 | 0.967 | 0.784 | 41 |
| Mash 2.3, k=12 | 1000 | 0.960 | 0.994 | 0.915 | 41 |
| Mash 2.3, k=14 | 1000 | 0.947 | 0.991 | 0.898 | 41 |
| Mash 2.3, k=16 | 1000 | 0.930 | 0.986 | 0.883 | 41 |
| Mash 2.3, k=21 | 1000 | 0.851 | 0.957 | 0.830 | 41 |

## Original MinHash with the best k per data set (chosen with the truth, as in the LexicHash paper; optimistic)

| sketch | pool | AUPRC |
|---|---|---|
| 100 | all_pairs | 0.737 |
| 100 | top_5n | 0.729 |

## Paired AUPRC difference (first minus second), all pairs, over data sets

| first | second | mean | 95 % bootstrap interval | first better on |
|---|---|---|---|---|
| LexicHash, ours: max-y (original score, C++) (100) | LexicHash, original (authors' Python): max-y (100) | +0.012 | +0.003 to +0.021 | 27 of 41 |
| LexicHash, ours: max-y (original score, C++) (100) | Mash 2.3, k=12 (100) | -0.030 | -0.054 to -0.009 | 14 of 41 |
| LexicHash, ours: max-y (original score, C++) (100) | MinHash, original (authors' Python), k=7 (100) | +0.705 | +0.678 to +0.730 | 41 of 41 |
| LexicHash, ours: max-y (original score, C++) (100) | MinHash, original (authors' Python), k=8 (100) | +0.679 | +0.652 to +0.703 | 41 of 41 |
| LexicHash, ours: max-y (original score, C++) (100) | MinHash, original (authors' Python), k=9 (100) | +0.508 | +0.475 to +0.541 | 41 of 41 |
| LexicHash, ours: max-y (original score, C++) (100) | MinHash, original (authors' Python), k=10 (100) | +0.213 | +0.174 to +0.254 | 39 of 41 |
| LexicHash, ours: max-y (original score, C++) (100) | MinHash, original (authors' Python), k=11 (100) | +0.040 | +0.008 to +0.072 | 27 of 41 |
| LexicHash, ours: max-y (original score, C++) (100) | MinHash, original (authors' Python), k=12 (100) | -0.017 | -0.041 to +0.008 | 19 of 41 |
| LexicHash, ours: max-y (original score, C++) (100) | MinHash, original (authors' Python), k=13 (100) | +0.003 | -0.021 to +0.026 | 21 of 41 |
| LexicHash, ours: max-y (original score, C++) (100) | MinHash, original (authors' Python), k=14 (100) | +0.062 | +0.037 to +0.086 | 34 of 41 |
| LexicHash, ours: max-y (original score, C++) (100) | MinHash, original (authors' Python), k=15 (100) | +0.133 | +0.108 to +0.158 | 40 of 41 |
| LexicHash, ours: max-y (original score, C++) (100) | MinHash, original (authors' Python), k=16 (100) | +0.211 | +0.185 to +0.238 | 40 of 41 |
| LexicHash, ours: max-y (original score, C++) (500) | LexicHash, original (authors' Python): max-y (500) | +0.001 | -0.003 to +0.006 | 19 of 41 |
| LexicHash, ours: max-y (original score, C++) (500) | Mash 2.3, k=12 (500) | -0.148 | -0.177 to -0.123 | 1 of 41 |
| LexicHash, ours: max-y (original score, C++) (500) | minimap2 ava-pb (score: overlap fraction) (-) | -0.191 | -0.221 to -0.166 | 0 of 41 |
| LexicHash, ours: exp-decay (0.1, top 100) (100) | LexicHash, original (authors' Python): max-y (100) | +0.149 | +0.132 to +0.171 | 41 of 41 |
| LexicHash, ours: exp-decay (0.1, top 100) (100) | Mash 2.3, k=12 (100) | +0.107 | +0.095 to +0.120 | 41 of 41 |
| LexicHash, ours: exp-decay (0.1, top 100) (100) | MinHash, original (authors' Python), k=7 (100) | +0.842 | +0.826 to +0.858 | 41 of 41 |
| LexicHash, ours: exp-decay (0.1, top 100) (100) | MinHash, original (authors' Python), k=8 (100) | +0.816 | +0.801 to +0.829 | 41 of 41 |
| LexicHash, ours: exp-decay (0.1, top 100) (100) | MinHash, original (authors' Python), k=9 (100) | +0.646 | +0.624 to +0.668 | 41 of 41 |
| LexicHash, ours: exp-decay (0.1, top 100) (100) | MinHash, original (authors' Python), k=10 (100) | +0.350 | +0.320 to +0.383 | 41 of 41 |
| LexicHash, ours: exp-decay (0.1, top 100) (100) | MinHash, original (authors' Python), k=11 (100) | +0.177 | +0.155 to +0.202 | 41 of 41 |
| LexicHash, ours: exp-decay (0.1, top 100) (100) | MinHash, original (authors' Python), k=12 (100) | +0.121 | +0.106 to +0.137 | 41 of 41 |
| LexicHash, ours: exp-decay (0.1, top 100) (100) | MinHash, original (authors' Python), k=13 (100) | +0.140 | +0.125 to +0.156 | 41 of 41 |
| LexicHash, ours: exp-decay (0.1, top 100) (100) | MinHash, original (authors' Python), k=14 (100) | +0.199 | +0.182 to +0.217 | 41 of 41 |
| LexicHash, ours: exp-decay (0.1, top 100) (100) | MinHash, original (authors' Python), k=15 (100) | +0.270 | +0.251 to +0.290 | 41 of 41 |
| LexicHash, ours: exp-decay (0.1, top 100) (100) | MinHash, original (authors' Python), k=16 (100) | +0.349 | +0.329 to +0.370 | 41 of 41 |
| LexicHash, ours: exp-decay (0.1, top 100) (500) | LexicHash, original (authors' Python): max-y (500) | +0.144 | +0.122 to +0.169 | 41 of 41 |
| LexicHash, ours: exp-decay (0.1, top 100) (500) | Mash 2.3, k=12 (500) | -0.006 | -0.013 to +0.003 | 9 of 41 |
| LexicHash, ours: exp-decay (0.1, top 100) (500) | minimap2 ava-pb (score: overlap fraction) (-) | -0.049 | -0.056 to -0.043 | 0 of 41 |
| LexicHash, ours: mean of top 100 (100) | LexicHash, original (authors' Python): max-y (100) | -0.093 | -0.124 to -0.060 | 5 of 41 |
| LexicHash, ours: mean of top 100 (100) | Mash 2.3, k=12 (100) | -0.135 | -0.149 to -0.120 | 0 of 41 |
| LexicHash, ours: mean of top 100 (100) | MinHash, original (authors' Python), k=7 (100) | +0.601 | +0.562 to +0.637 | 41 of 41 |
| LexicHash, ours: mean of top 100 (100) | MinHash, original (authors' Python), k=8 (100) | +0.574 | +0.538 to +0.608 | 41 of 41 |
| LexicHash, ours: mean of top 100 (100) | MinHash, original (authors' Python), k=9 (100) | +0.404 | +0.378 to +0.431 | 41 of 41 |
| LexicHash, ours: mean of top 100 (100) | MinHash, original (authors' Python), k=10 (100) | +0.109 | +0.082 to +0.137 | 40 of 41 |
| LexicHash, ours: mean of top 100 (100) | MinHash, original (authors' Python), k=11 (100) | -0.064 | -0.082 to -0.046 | 7 of 41 |
| LexicHash, ours: mean of top 100 (100) | MinHash, original (authors' Python), k=12 (100) | -0.121 | -0.135 to -0.107 | 0 of 41 |
| LexicHash, ours: mean of top 100 (100) | MinHash, original (authors' Python), k=13 (100) | -0.102 | -0.112 to -0.092 | 0 of 41 |
| LexicHash, ours: mean of top 100 (100) | MinHash, original (authors' Python), k=14 (100) | -0.043 | -0.052 to -0.033 | 3 of 41 |
| LexicHash, ours: mean of top 100 (100) | MinHash, original (authors' Python), k=15 (100) | +0.028 | +0.018 to +0.038 | 35 of 41 |
| LexicHash, ours: mean of top 100 (100) | MinHash, original (authors' Python), k=16 (100) | +0.107 | +0.096 to +0.117 | 40 of 41 |
| LexicHash, ours: mean of top 100 (500) | LexicHash, original (authors' Python): max-y (500) | +0.142 | +0.116 to +0.171 | 41 of 41 |
| LexicHash, ours: mean of top 100 (500) | Mash 2.3, k=12 (500) | -0.008 | -0.013 to -0.002 | 5 of 41 |
| LexicHash, ours: mean of top 100 (500) | minimap2 ava-pb (score: overlap fraction) (-) | -0.051 | -0.058 to -0.045 | 0 of 41 |
| LexicHash, ours: exp-decay (0.02, all masks) (100) | LexicHash, original (authors' Python): max-y (100) | +0.074 | +0.052 to +0.101 | 38 of 41 |
| LexicHash, ours: exp-decay (0.02, all masks) (100) | Mash 2.3, k=12 (100) | +0.032 | +0.026 to +0.039 | 39 of 41 |
| LexicHash, ours: exp-decay (0.02, all masks) (100) | MinHash, original (authors' Python), k=7 (100) | +0.768 | +0.741 to +0.792 | 41 of 41 |
| LexicHash, ours: exp-decay (0.02, all masks) (100) | MinHash, original (authors' Python), k=8 (100) | +0.741 | +0.717 to +0.763 | 41 of 41 |
| LexicHash, ours: exp-decay (0.02, all masks) (100) | MinHash, original (authors' Python), k=9 (100) | +0.571 | +0.551 to +0.593 | 41 of 41 |
| LexicHash, ours: exp-decay (0.02, all masks) (100) | MinHash, original (authors' Python), k=10 (100) | +0.276 | +0.251 to +0.303 | 41 of 41 |
| LexicHash, ours: exp-decay (0.02, all masks) (100) | MinHash, original (authors' Python), k=11 (100) | +0.103 | +0.087 to +0.120 | 41 of 41 |
| LexicHash, ours: exp-decay (0.02, all masks) (100) | MinHash, original (authors' Python), k=12 (100) | +0.046 | +0.038 to +0.055 | 41 of 41 |
| LexicHash, ours: exp-decay (0.02, all masks) (100) | MinHash, original (authors' Python), k=13 (100) | +0.065 | +0.058 to +0.072 | 41 of 41 |
| LexicHash, ours: exp-decay (0.02, all masks) (100) | MinHash, original (authors' Python), k=14 (100) | +0.124 | +0.116 to +0.133 | 41 of 41 |
| LexicHash, ours: exp-decay (0.02, all masks) (100) | MinHash, original (authors' Python), k=15 (100) | +0.195 | +0.185 to +0.206 | 41 of 41 |
| LexicHash, ours: exp-decay (0.02, all masks) (100) | MinHash, original (authors' Python), k=16 (100) | +0.274 | +0.262 to +0.286 | 41 of 41 |
| LexicHash, ours: exp-decay (0.02, all masks) (500) | LexicHash, original (authors' Python): max-y (500) | +0.153 | +0.128 to +0.181 | 41 of 41 |
| LexicHash, ours: exp-decay (0.02, all masks) (500) | Mash 2.3, k=12 (500) | +0.003 | -0.002 to +0.011 | 17 of 41 |
| LexicHash, ours: exp-decay (0.02, all masks) (500) | minimap2 ava-pb (score: overlap fraction) (-) | -0.040 | -0.045 to -0.036 | 0 of 41 |
| LexicHash, ours: count of y >= 14 (100) | LexicHash, original (authors' Python): max-y (100) | +0.037 | +0.019 to +0.060 | 29 of 41 |
| LexicHash, ours: count of y >= 14 (100) | Mash 2.3, k=12 (100) | -0.005 | -0.012 to +0.003 | 17 of 41 |
| LexicHash, ours: count of y >= 14 (100) | MinHash, original (authors' Python), k=7 (100) | +0.730 | +0.707 to +0.753 | 41 of 41 |
| LexicHash, ours: count of y >= 14 (100) | MinHash, original (authors' Python), k=8 (100) | +0.704 | +0.683 to +0.724 | 41 of 41 |
| LexicHash, ours: count of y >= 14 (100) | MinHash, original (authors' Python), k=9 (100) | +0.534 | +0.513 to +0.555 | 41 of 41 |
| LexicHash, ours: count of y >= 14 (100) | MinHash, original (authors' Python), k=10 (100) | +0.239 | +0.212 to +0.268 | 41 of 41 |
| LexicHash, ours: count of y >= 14 (100) | MinHash, original (authors' Python), k=11 (100) | +0.065 | +0.048 to +0.086 | 36 of 41 |
| LexicHash, ours: count of y >= 14 (100) | MinHash, original (authors' Python), k=12 (100) | +0.009 | -0.001 to +0.021 | 25 of 41 |
| LexicHash, ours: count of y >= 14 (100) | MinHash, original (authors' Python), k=13 (100) | +0.028 | +0.019 to +0.039 | 36 of 41 |
| LexicHash, ours: count of y >= 14 (100) | MinHash, original (authors' Python), k=14 (100) | +0.087 | +0.077 to +0.099 | 41 of 41 |
| LexicHash, ours: count of y >= 14 (100) | MinHash, original (authors' Python), k=15 (100) | +0.158 | +0.147 to +0.170 | 41 of 41 |
| LexicHash, ours: count of y >= 14 (100) | MinHash, original (authors' Python), k=16 (100) | +0.237 | +0.224 to +0.250 | 41 of 41 |
| LexicHash, ours: count of y >= 14 (500) | LexicHash, original (authors' Python): max-y (500) | +0.135 | +0.112 to +0.162 | 41 of 41 |
| LexicHash, ours: count of y >= 14 (500) | Mash 2.3, k=12 (500) | -0.015 | -0.021 to -0.007 | 2 of 41 |
| LexicHash, ours: count of y >= 14 (500) | minimap2 ava-pb (score: overlap fraction) (-) | -0.058 | -0.066 to -0.051 | 0 of 41 |
| Mash 2.3, k=12 (1000) | minimap2 ava-pb (score: overlap fraction) (-) | -0.027 | -0.035 to -0.021 | 0 of 41 |

## Run time and peak memory, one thread (median over the data sets timed)

Measured with os.wait4 on the process of each tool, on the same machine (the 2-core x86-64 sandbox) one run at a time (two data sets side by side on the 2 cores for the original code, Mash and LexicHash C++). LexicHash C++ = sketching + pair stage at alpha 5 (pool of 5n pairs), no reverse complements, the same settings as the original-code runs. The authors note that their MinHash is a Python implementation that could be optimised, so its times are not directly comparable.

| method | sketch | wall s | CPU s | peak memory MB | data sets |
|---|---|---|---|---|---|
| minimap2 ava-ont |  | 2.7 | 2.7 | 271 | 41 |
| minimap2 ava-pb |  | 2.5 | 2.4 | 159 | 41 |
| LexicHash C++ (ours, fast sketching, branch sketch-speed) | 100 | 5.0 | 5.0 | 30 | 41 |
| LexicHash C++ (ours, fast sketching, branch sketch-speed) | 500 | 24.1 | 23.9 | 41 | 41 |
| LexicHash C++ (ours, reference sketching) | 100 | 7.9 | 7.9 | 30 | 41 |
| LexicHash C++ (ours, reference sketching) | 500 | 38.5 | 38.2 | 41 | 41 |
| Mash 2.3, k=12 (sketch + dist) | 100 | 2.4 | 2.3 | 34 | 41 |
| Mash 2.3, k=12 (sketch + dist) | 500 | 7.0 | 6.9 | 158 | 41 |
| Mash 2.3, k=12 (sketch + dist) | 1000 | 12.6 | 12.7 | 191 | 41 |
| LexicHash (authors' Python) | 100 | 7.7 | 7.5 | 93 | 41 |
| LexicHash (authors' Python) | 500 | 34.1 | 33.7 | 153 | 41 |
