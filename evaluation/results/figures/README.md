# Paper figures (draft, 8 Dec 2026)

| File | Content |
|---|---|
| `fig_baselines_sketch_size.png` | a: mean AUPRC over the 41 NCTC sets against hashes (masks) per read, for our two decay scores, Mash k=12 and the authors' LexicHash, minimap2 as a line (95 % bootstrap intervals over sets); b, c: per-set AUPRC, ours against Mash, at 100 and 500 per read. Data: `evaluation/results/baselines/summary_long.csv`. |
| `fig_pr_curves.png` | Precision-recall curves on NCTC2218 (the original paper's example) and NCTC4672 (hardest set for our best score): ours (two decays), Mash k=12 (500), the authors' LexicHash (500), minimap2 ava-pb. Per-pair scores from `evaluation/pr_curve_scores.py` (mask seed 1). |

Drawn with matplotlib (page width 7.2 in, 400 dpi) in recorded analysis cells; the AUPRC of each curve matches the baseline table for seed 1 (NCTC2218: ours 0.944 / 0.928, Mash 0.958, authors' 0.801, minimap2 0.995; NCTC4672: 0.863 / 0.873, 0.735, 0.732, 0.923).
