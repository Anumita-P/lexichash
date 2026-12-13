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

## Addendum 1 (12 Dec 2026, after review)

**E1. Intervals for the coherence gain** (`coherence_gain_ci.csv`).
- Gain in AUPRC from adding offset coherence, using out-of-fold predictions from the same 5-fold models.
- 95% intervals from 500 bootstrap resamples of reads: keys resampled together by their lower-indexed read, so that keys sharing a read are not treated as independent.

| seed | keys ≥ 2 (truth) | gain, all | 95% interval | keys 2-9 (truth) | gain, 2-9 | 95% interval |
|---|---|---|---|---|---|---|
| 1 | 133,814 (2,150) | 0.0068 | 0.0048-0.0089 | 132,247 (584) | 0.049 | 0.036-0.062 |
| 2 | 319,442 (2,623) | 0.0121 | 0.0091-0.0152 | 317,507 (690) | 0.088 | 0.070-0.104 |
| 3 | 189,342 (2,253) | 0.0079 | 0.0057-0.0101 | 187,694 (607) | 0.062 | 0.044-0.082 |
| 4 | 400,688 (2,608) | 0.0081 | 0.0065-0.0098 | 398,808 (735) | 0.060 | 0.045-0.073 |

**E2. Corrections to how the results are quoted.**
- **The 2-9 gain** spans +0.049 to +0.088 across the four seeds. Seed 1 gives 0.049, so a quoted range of +0.060 to +0.088 leaves it out.
- **When the 2-9 subset was defined.** It was chosen in batch 46 after the seed-1 stratified table had been seen, so seed 1 is not a pre-specified test of it. For seeds 2-4 it was fixed before they ran.
- **What the four seeds are not.** They are four mask configurations on the same reads, truth and models. They are not independent biological replicates, so the gains are replications in mask choice only.
- **Alignment characteristics as a control.** Adding them to the model was not done. Truth is defined from minimap2 alignments, so they would partly encode the label.

**E3. Claims as they now stand** (kept separate, following the review):
1. **Workload mechanism.** A composition-preserving order-3 null reproduces most of the large-group workload and much of its per-mask distribution. Its residual (the heaviest groups, the over-represented strings) is not attributed to repeats.
2. **Workload variability.** The volume and concentration of the workload depend on the mask seed: 2.4-fold across four seeds; the top-5-mask share 0.23-0.32. Its broad composition-associated pattern persists.
3. **Discrimination.** True pairs accumulate matches at one offset more often than unsupported pairs: 0.72-0.75 vs 0.07-0.11, given ≥ 2 matching masks. Coherence adds AUPRC with intervals above zero in every seed. Most of it comes where the match count is ambiguous.

**Cautions that apply to all three:**
- the reads are degree-selected (batch 46 Addendum 2);
- the null is not a genome model;
- four seeds show that the workload varies but do not characterise its distribution;
- the truth file's degree distribution does not match the supplement's description, so it is not treated as a complete or uniformly defined set of overlaps.

## Addendum 2 (13 Dec 2026): seeds 5-20 added (20 seeds in all)

Everything is as in this batch: the same reads, truth, chains, sketch code and settings, and the batch-46 thresholds. Seeds
5-20 are new mask draws. For every seed the recomputed values equal all 2,000,000 stored values. Files:
- `seed_summary_20.csv`: one row per seed;
- `seed_distribution_20.csv`: median, minimum, 10th and 90th percentiles, maximum;
- `fig_seed_variability.png`;
- `summary_seed{1..20}.json`.

The 20 seeds are mask draws on one data set, not biological replicates. For seeds 5-20, AUPRC gains are point estimates without
intervals.

![Seed variability](fig_seed_variability.png)

The figure has two panels:
- (a) Large-group sightings per seed against the number of masks that prefer A or T at ≥ 10 of their first 14 positions. Seed 1 (batch 46) is circled.
- (b) Share of keys on one offset (≥ 80% of matching masks within 500 bp of the median offset), among keys with ≥ 2 matching masks: truth vs unsupported, per seed.

Across the 20 seeds:

| Quantity | median | 10th-90th pct | range |
|---|---|---|---|
| large-group sightings | 1.10M | 0.78M-1.34M | 0.66M-1.57M |
| large groups | 3,790 | 3,485-4,259 | 3,126-5,065 |
| groups with ≥ 100 rows | 21.5 | 16-32.5 | 11-37 |
| largest group (rows) | 335 | 254-510 | 220-971 |
| volume share of the 5 heaviest masks | 0.29 | 0.24-0.38 | 0.22-0.55 |
| Spearman, per-mask volume vs A/T preferences | 0.49 | 0.44-0.53 | 0.42-0.57 |
| masks with ≥ 10 A/T preferences | 45 | 38-50 | 31-53 |
| share of sightings in those masks | 0.45 | — | 0.35-0.66 |
| sightings: composition / unexplained / over-represented | 0.73 / 0.17 / 0.07 | — | 0.63-0.87 / 0.07-0.28 / 0.02-0.16 |
| sightings: low complexity / recorded overlap | 0.024 / 0.012 | — | 0.015-0.032 / 0.010-0.014 |
| truth keys with ≥ 2 / ≥ 5 matching masks | 0.971 / 0.903 | — | 0.961-0.978 / 0.886-0.920 |
| unsupported keys with ≥ 2 / ≥ 5 | 0.277 / 0.0015 | — | 0.227-0.335 / 0.0008-0.0061 |
| truth keys on one offset, given ≥ 2 | 0.737 | 0.721-0.746 | 0.721-0.749 |
| unsupported keys on one offset, given ≥ 2 | 0.089 | 0.062-0.111 | 0.061-0.135 |
| AUPRC, all keys with ≥ 2: base / gain from coherence | 0.944 / +0.011 | — | 0.900-0.962 / +0.004-+0.017 |
| AUPRC, 2-9 matching masks: base / gain | 0.659 / +0.072 | 0.569-0.730 / +0.047-+0.095 | 0.409-0.754 / +0.033-+0.113 |

**Spearman across seeds**, total sightings against:
- the number of masks with ≥ 10 A/T preferences: 0.43;
- groups with ≥ 100 rows: 0.67;
- the top-5 share: 0.64.

**Interpretation (not measured).**
- **What the A/T count leaves out.** The number of A/T-preferring masks alone explains only part of the variation in workload between seeds. The tail (very large groups) and the concentration in a few masks track total workload more closely: which strings the A/T-preferring masks happen to rank first matters, not only how many such masks there are.
- **The positional signal is stable.** Across 20 mask draws it stays within narrow bounds (truth 0.72-0.75, unsupported 0.06-0.14). The coherence gain is positive in every seed.
- **The base separation varies with the seed** (AUPRC at 2-9 matching masks 0.41-0.75).

## Addendum 3 (13 Dec 2026): intervals for seeds 5-20

Same method as Addendum 1 (E1): 95% read-cluster bootstrap, 500 resamples, cross-validated logistic AUPRC with vs without offset coherence. Same reads, truth (3,568 keys, self lines excluded), code and thresholds.

*["All keys" clarified in Addendum 4.]*

| seed | gain, all keys [95% CI] | gain, 2-9 matching masks [95% CI] |
|---|---|---|
| 5 | +0.0123 [0.0096, 0.0154] | +0.0872 [0.0668, 0.1066] |
| 6 | +0.0119 [0.0094, 0.0148] | +0.0743 [0.0600, 0.0898] |
| 7 | +0.0091 [0.0067, 0.0115] | +0.0593 [0.0459, 0.0735] |
| 8 | +0.0153 [0.0120, 0.0187] | +0.0962 [0.0789, 0.1134] |
| 9 | +0.0089 [0.0067, 0.0110] | +0.0649 [0.0480, 0.0812] |
| 10 | +0.0169 [0.0137, 0.0207] | +0.1126 [0.0908, 0.1364] |
| 11 | +0.0119 [0.0091, 0.0147] | +0.0719 [0.0579, 0.0865] |
| 12 | +0.0122 [0.0096, 0.0154] | +0.0869 [0.0681, 0.1075] |
| 13 | +0.0063 [0.0047, 0.0082] | +0.0535 [0.0395, 0.0704] |
| 14 | +0.0083 [0.0061, 0.0108] | +0.0503 [0.0355, 0.0620] |
| 15 | +0.0045 [0.0033, 0.0060] | +0.0328 [0.0223, 0.0429] |
| 16 | +0.0036 [0.0019, 0.0052] | +0.0329 [0.0229, 0.0438] |
| 17 | +0.0144 [0.0113, 0.0176] | +0.0919 [0.0730, 0.1125] |
| 18 | +0.0112 [0.0087, 0.0134] | +0.0796 [0.0640, 0.0940] |
| 19 | +0.0110 [0.0085, 0.0135] | +0.0948 [0.0682, 0.1166] |
| 20 | +0.0101 [0.0077, 0.0128] | +0.0729 [0.0512, 0.0952] |

**Over all 20 seeds (seeds 1-4 from Addendum 1):**
- Every lower bound is above zero, in both strata.
- All keys: median gain +0.0106 (range +0.0036 to +0.0169). The lowest lower bound is 0.0019 (seed 16).
- 2-9 matching masks: median +0.0724 (range +0.0328 to +0.1126). The lowest lower bound is 0.0223 (seed 15).

The size of the gain depends on the mask draw, by a factor of about 3.5 at 2-9 matching masks. Its sign does not.

File: `coherence_gain_ci_5to20.csv` (seeds 1-4 stay in `coherence_gain_ci.csv`).

## Addendum 4 (13 Dec 2026): what the gain is measured on

This clarifies Addendum 3, marked *["All keys" clarified in Addendum 4]*. The numbers are unchanged.

- **"All keys"** means keys with ≥ 2 matching masks that are either truth or unsupported. Offset coherence is undefined at 1 matching mask. Recorded overlaps below θ = 0.2 are left out.
- **The base model** is a logistic model on log matching masks, longest shared prefix, and the log lengths of both reads. The coherence model adds offset coherence. Both use 5-fold cross-validation with one fixed split (random_state 0).
- **The intervals** resample reads over fixed out-of-fold predictions. They cover evaluation sampling, not refitting or the choice of split.
- **Gain relative to headroom.** The base AUPRC is about 0.90-0.96 for ≥ 2 masks and 0.41-0.75 for 2-9 masks. Coherence closes a similar share of the remaining gap, 1 − base AUPRC, in both groups. The median share is 0.193 for ≥ 2 masks (range 0.069-0.273) and 0.209 for 2-9 masks (range 0.098-0.304). The larger absolute gain at 2-9 masks therefore mostly reflects more headroom there, not a different effect.

**Figure** (`fig_coherence_gain_by_seed.png`, drawn by `fig_coherence_gain_by_seed.py`; data in `coherence_gain_by_seed.csv`):
- (a) gain with 95% interval per seed, keys with ≥ 2 matching masks;
- (b) the same for 2-9 matching masks;
- (c) share of the remaining AUPRC gap closed, both groups (point estimates; no intervals were computed for this share).
