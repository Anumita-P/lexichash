# Scorer comparison on all 41 NCTC data sets (run on the IIT Madras Aqua cluster, 2 Dec 2026)

Resolve-list item 11. The same comparison as `evaluation/results/scorer_ablation_NCTC1080.md`, repeated on the 41 data sets of the
Spectral Jaccard Similarity repository (about 1,000 reads each, mean length 7-17 kb).

Settings: 500 masks, seeds 1, 2, 3 (mean over seeds per data set), no reverse complements, true overlap theta >= 0.2 (DALIGNER ground
truth of that repository, converted by `evaluation/prepare_nctc.py`), pools `all_pairs` and `pipeline_a5` (top 5n pairs).
Scorers: original max-y, exponential decay (0.1, top 100), mean of the top 100 match lengths. One job per data set (`hpc/submit_nctc.sh`,
8 cores, 1-5 minutes each), summary by `hpc/job_nctc_summary.sh`.

| File | Content |
|---|---|
| `multi_dataset_summary.md` | pooled tables (mean AUROC / AUPRC, paired change vs max-y with a bootstrap 95 % interval over data sets) and the per-data-set table |
| `multi_dataset_long.csv` | one row per data set, pool and scorer (AUROC, AUPRC, precision at n_true) |
| `multi_dataset_auprc.png` | AUPRC of exp-decay against max-y, one point per data set (all 41 above the diagonal) |
| `runs/<data set>.csv`, `runs/<data set>_summary.csv` | raw rows (per seed, scorer, parameter) and the per-data-set summary |

Headline (mean AUPRC): all pairs 0.799 (max-y), 0.941 (exp-decay, +0.142, 95 % CI +0.121 to +0.166), 0.939 (mean of top 100, +0.140);
pipeline 0.776, 0.899 (+0.123, +0.106 to +0.142), 0.914 (+0.139, +0.120 to +0.159). Better on 41 of 41 data sets for both new scorers in
both pools. Mean AUROC changes by at most 0.003.
