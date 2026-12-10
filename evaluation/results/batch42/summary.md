# Real reads: Mash and minimap2 beside LexicHash (batch 42)

Mean AUPRC over the 3 sets of each kind; reads as sequenced (both strands), all pairs, theta >= 0.2. minimap2 2.31 (official binary, both strands kept), Mash 2.3 (official binary, canonical k-mers), LexicHash strand-aware at 500 masks (mask seeds 1-3 averaged per set). Written by `evaluation/real_baselines_summary.py`.

| Method | HiFi | HiFi held-out | Nanopore | Nanopore held-out |
|---|---|---|---|---|
| LexicHash, max y (original score) | 0.469 | 0.558 | 0.670 | 0.684 |
| LexicHash, mean of top 100 | 0.791 | 0.818 | 0.941 | 0.945 |
| LexicHash, exp-decay (0.1, top 100) | 0.790 | 0.817 | 0.912 | 0.915 |
| LexicHash, exp-decay (0.02, all masks) | 0.992 | 0.995 | 0.935 | 0.939 |
| minimap2 ava-ont (theta_est) | 0.992 | 0.995 | 0.990 | 0.992 |
| minimap2 ava-pb (theta_est) | 0.993 | 0.996 | 0.981 | 0.983 |
| Mash k=12, 100 hashes | 0.989 | 0.992 | 0.887 | 0.886 |
| Mash k=12, 500 hashes | 0.993 | 0.996 | 0.951 | 0.954 |
| Mash k=12, 1000 hashes | 0.994 | 0.996 | 0.957 | 0.961 |
| Mash k=14, 100 hashes | 0.992 | 0.993 | 0.870 | 0.877 |
| Mash k=14, 500 hashes | 0.996 | 0.997 | 0.949 | 0.951 |
| Mash k=14, 1000 hashes | 0.995 | 0.997 | 0.953 | 0.956 |
| Mash k=16, 100 hashes | 0.990 | 0.992 | 0.850 | 0.855 |
| Mash k=16, 500 hashes | 0.994 | 0.996 | 0.931 | 0.936 |
| Mash k=16, 1000 hashes | 0.994 | 0.996 | 0.941 | 0.944 |
| Mash k=21, 100 hashes | 0.991 | 0.992 | 0.755 | 0.756 |
| Mash k=21, 500 hashes | 0.994 | 0.996 | 0.898 | 0.903 |
| Mash k=21, 1000 hashes | 0.994 | 0.996 | 0.917 | 0.920 |

- LexicHash exp-decay (0.02, all masks) minus minimap2 ava-pb (theta_est): mean -0.023 over 12 sets, better on 1 (HiFi -0.001, Nanopore -0.045).
- LexicHash exp-decay (0.02, all masks) minus minimap2 ava-ont (theta_est): mean -0.027 over 12 sets, better on 2 (HiFi -0.000, Nanopore -0.054).
- LexicHash exp-decay (0.02, all masks) minus Mash k=12, 500 hashes: mean -0.008 over 12 sets, better on 0 (HiFi -0.001, Nanopore -0.015).
- LexicHash exp-decay (0.02, all masks) minus Mash k=21, 1000 hashes: mean +0.008 over 12 sets, better on 6 (HiFi -0.002, Nanopore +0.019).

## Forward-strand copies (every read on the forward strand; same-strand modes)

| Method | HiFi | HiFi held-out | Nanopore | Nanopore held-out |
|---|---|---|---|---|
| minimap2 ava-ont (theta_est) | 0.995 | 0.996 | 0.992 | 0.993 |
| minimap2 ava-pb (theta_est) | 0.995 | 0.996 | 0.983 | 0.984 |
| Mash k=12, 100 hashes | 0.992 | 0.992 | 0.896 | 0.896 |
| Mash k=12, 500 hashes | 0.995 | 0.996 | 0.958 | 0.958 |
| Mash k=12, 1000 hashes | 0.996 | 0.996 | 0.963 | 0.964 |
| Mash k=14, 100 hashes | 0.991 | 0.992 | 0.883 | 0.885 |
| Mash k=14, 500 hashes | 0.996 | 0.996 | 0.951 | 0.951 |
| Mash k=14, 1000 hashes | 0.996 | 0.996 | 0.955 | 0.957 |
| Mash k=16, 100 hashes | 0.991 | 0.991 | 0.862 | 0.861 |
| Mash k=16, 500 hashes | 0.995 | 0.996 | 0.937 | 0.940 |
| Mash k=16, 1000 hashes | 0.995 | 0.996 | 0.946 | 0.947 |
| Mash k=21, 100 hashes | 0.991 | 0.992 | 0.762 | 0.757 |
| Mash k=21, 500 hashes | 0.995 | 0.995 | 0.904 | 0.904 |
| Mash k=21, 1000 hashes | 0.996 | 0.996 | 0.922 | 0.922 |

## Run time (median wall seconds per set, one thread, shared two-core sandbox; indicative only)

| Method | HiFi | HiFi held-out | Nanopore | Nanopore held-out |
|---|---|---|---|---|
| minimap2 ava-ont (theta_est) | 5.0 | 4.8 | 2.3 | 2.2 |
| minimap2 ava-pb (theta_est) | 4.3 | 3.8 | 1.7 | 1.5 |
| Mash k=12, 500 hashes | 6.4 | 6.6 | 7.0 | 6.8 |
| Mash k=14, 500 hashes | 6.3 | 6.0 | 7.1 | 7.0 |
| Mash k=16, 500 hashes | 5.8 | 6.2 | 7.0 | 6.4 |
| Mash k=21, 500 hashes | 6.9 | 6.8 | 7.2 | 7.1 |
