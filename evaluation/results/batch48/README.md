# Batch 48: mask-seed sensitivity of the batch 46 measurements (12 Dec 2026)

This batch repeats the batch 46 measurements with mask seeds 2, 3 and 4. The reads, truth and minimap2 chains are the same, and every threshold is as in batch 46: level 14, ≥ 10 rows, sdust 20 / tandem 0.8, obs/exp 3 and 10, chain score 1000. Nothing was recalibrated.

The same function (`seed_run` in `../../pf_groups/pf_groups_analysis.py`) run on seed 1 reproduces every batch-46 number exactly. For each seed, positions were reconstructed with the reference selection code; the recomputed values equal all 2,000,000 stored values.

**Files.**
- `seed_summary.csv`: the common table below, one row per seed.
- `batch47_48.ipynb`: the cells, shared with batch 47.
- Summary per seed: `summary_seed{1,2,3,4}.json`.

## Measured

| | seed 1 (batch 46) | seed 2 | seed 3 | seed 4 |
|---|---|---|---|---|
| large groups | 3,126 | 5,065 | 3,313 | 4,228 |
| sightings in large groups | 660,944 | 1,279,244 | 873,076 | 1,571,409 |
| group rows: median / 90th pct / max | 13 / 25 / 220 | 13 / 28 / 441 | 13 / 28 / 244 | 14 / 31 / 441 |
| share of volume in the 5 heaviest masks | 0.238 | 0.228 | 0.276 | 0.324 |
| Spearman: per-mask volume vs A/T preferences | 0.42 | 0.51 | 0.45 | 0.45 |
| median volume per mask, 0-5 / 6-7 / 8-9 / 10-14 A/T preferences | 66 / 128 / 341 / 1,864 | 66 / 132 / 795 / 3,331 | 55 / 136 / 418 / 5,653 | 55 / 171 / 504 / 7,469 |
| sightings: composition / unexplained / over-represented | 0.691 / 0.166 / 0.103 | 0.734 / 0.189 / 0.037 | 0.679 / 0.188 / 0.099 | 0.625 / 0.212 / 0.122 |
| sightings: low complexity / recorded overlap / ambiguous | 0.025 / 0.014 / 0.002 | 0.027 / 0.012 / 0.002 | 0.021 / 0.012 / 0.002 | 0.029 / 0.010 / 0.002 |
| groups labelled composition | 0.898 | 0.917 | 0.878 | 0.910 |
| keys in large groups (truth keys among them) | 584,914 (2,207) | 1,041,671 (2,696) | 747,708 (2,318) | 1,195,639 (2,681) |
| truth keys: share with ≥ 2 / ≥ 5 matching masks | 0.974 / 0.913 | 0.973 / 0.905 | 0.972 / 0.897 | 0.973 / 0.897 |
| truth keys: one offset, given ≥ 2 | 0.746 | 0.730 | 0.746 | 0.721 |
| unsupported keys: share with ≥ 2 / ≥ 5 | 0.227 / 0.001 | 0.306 / 0.002 | 0.252 / 0.001 | 0.335 / 0.006 |
| unsupported keys: one offset, given ≥ 2 | 0.106 | 0.072 | 0.103 | 0.109 |
| AUPRC, all keys with ≥ 2: base → + coherence | 0.962 → 0.969 | 0.941 → 0.954 | 0.939 → 0.947 | 0.900 → 0.908 |
| AUPRC, keys with 2-9 matching masks: base → + coherence | 0.754 → 0.803 | 0.658 → 0.746 | 0.635 → 0.697 | 0.409 → 0.469 |

Masks with ≥ 10 A/T preferences among their first 14 positions: 41 / 50 / 38 / 46 for seeds 1-4.

The AUPRC rows come from a 5-fold cross-validated logistic model on log matching masks, longest prefix and both log read lengths, with offset coherence added.

## Interpretation (not measured)

- **Workload depends on the seed.** Large-group sightings vary 2.4-fold between seeds (0.66M to 1.57M), as do the heaviest groups (220 to 441 rows). The dependence on A/T-preferring masks appears in every seed, and the volume of the most A/T-preferring masks differs most between seeds. So the workload of a run depends on which masks are drawn, through their composition.
- **The classification is stable in kind.** Composition 63-73% of sightings and 88-92% of groups, low complexity 2-3%, recorded overlaps about 1%. The over-represented class varies most (4-12%). That fits it coming from specific strings that only some masks rank first.
- **The positional signal is robust to the seed.**
  - Truth keys: 97% have ≥ 2 matching masks, about 90% have ≥ 5, and 72-75% of those with ≥ 2 sit on one offset.
  - Unsupported keys: 7-11% sit on one offset.
  - Coherence adds to the match-count features in every seed: +0.007 to +0.012 AUPRC overall, and +0.05 to +0.09 where the classes overlap in match count. The base separation weakens as a seed's unsupported workload grows (seed 4).
- **Against the reviewer's table (with batch 47).** The null reproduces the group volumes and most of the mask skew, and the positional results are similar across seeds. That is the first row: a composition-mask interaction that is robust to the seed, with a positional signal that is robust too. The qualification from batch 47 stands: the null does not reproduce the largest groups or the over-represented strings.

## Limits

- Four seeds.
- One data set (P. falciparum).
- Truth from the original authors (minimap2 2.17, degree-selected reads; batch 46 Addendum 2).
- The models are one cross-validation split each, with no interval.
