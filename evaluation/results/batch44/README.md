# Batch 44: the original paper's MinHash comparison, checked on NCTC2218

The LexicHash paper (Greenberg et al. 2023, Bioinformatics 39:btad652, Section 3.1, read in full 12 Dec 2026) reports, at 100 hash
functions, a mean AUPRC 20.9 % higher (AUROC 14.7 % higher) for LexicHash than for MinHash k = 12 on 40 NCTC sets, and on NCTC2218
(Fig. 5a, b) AUPRC 0.85 against 0.73 (MinHash k = 12) and AUROC 0.98 against 0.94 (MinHash k = 10). Its runs add the reverse
complements of every read; truth is DALIGNER at theta 0.2.

Here: the authors' code, upstream commit 39eb919, unmodified (`run.sh`: LexicHash and MinHash k = 12, 100 hash functions, with and
without `--no_rc`, one CPU), scored with the authors' own evaluation code (`LexicHash/utils/metric_utils.py`: get_gt_df,
get_pred_df, get_overlaps, sklearn average_precision_score; `eval.py`), truth from the Spectral Jaccard Similarity repository
(same reads as the paper's data), theta > 0.2 and > 0.3. Output: `nctc2218_authors_eval.txt`; raw alignment files `*_aln.tsv.gz`.

| Setting (theta > 0.2) | LexicHash AUPRC | MinHash k=12 AUPRC | LexicHash AUROC | MinHash k=12 AUROC |
|---|---|---|---|---|
| paper (Fig. 5) | 0.85 | 0.73 | 0.98 | 0.94 (k = 10) |
| reverse complements on (as in the paper) | 0.499 | 0.446 | 0.984 | 0.934 |
| reverse complements off | 0.720 | 0.770 | 0.943 | 0.938 |

With reverse complements on, the code reports 7,686 opposite-strand pairs (of 17,131), many with y = 32; the NCTC truth lists
same-strand overlaps only, so they count as false. The paper's direction (LexicHash ahead) appears only with reverse complements on,
and its AUROC values are close to that setting, but neither setting gives its AUPRC values. The masks and hash functions of the
original code have no fixed seed, so a rerun differs slightly. One data set only; the 41-set comparison without reverse
complements is in `evaluation/results/baselines/` (authors' LexicHash 0.704, MinHash k = 12 0.733, all pairs).
