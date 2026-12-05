# Mask permutations: 4 cyclic orders against all 24

41 data sets, 500 masks, max_k 32, min_k 14, alpha 5, no rc. Seeds: cyclic [1, 2, 3]; cyclic_permfmt [1]; perm24 [1, 2, 3]. AUPRC averaged over seeds per data set, then over data sets; each difference uses the cyclic arm on the same seeds as the other arm, paired by data set; 95% bootstrap interval over data sets (10,000 resamples).

## Pool pipeline_a5

| Scorer | cyclic (seeds 1,2,3) | cyclic_permfmt (seeds 1) | perm24 (seeds 1,2,3) |
|---|---|---|---|
| maxy | 0.7764 | 0.7744 | 0.7730 |
| expdecay | 0.8991 | 0.8973 | 0.8980 |
| mean100 | 0.9141 | 0.9122 | 0.9136 |

| Scorer | Difference (same seeds) | Mean | 95% interval | Better on |
|---|---|---|---|---|
| maxy | cyclic_permfmt - cyclic (seeds 1) | +0.0000 | -0.0000 to +0.0000 | 19 of 41 |
| maxy | perm24 - cyclic (seeds 1,2,3) | -0.0034 | -0.0067 to +0.0001 | 11 of 41 |
| expdecay | cyclic_permfmt - cyclic (seeds 1) | +0.0000 | -0.0000 to +0.0000 | 20 of 41 |
| expdecay | perm24 - cyclic (seeds 1,2,3) | -0.0011 | -0.0032 to +0.0010 | 16 of 41 |
| mean100 | cyclic_permfmt - cyclic (seeds 1) | +0.0000 | -0.0000 to +0.0000 | 20 of 41 |
| mean100 | perm24 - cyclic (seeds 1,2,3) | -0.0005 | -0.0024 to +0.0014 | 17 of 41 |

## Pool all_pairs

| Scorer | cyclic (seeds 1,2,3) | cyclic_permfmt (seeds 1) | perm24 (seeds 1,2,3) |
|---|---|---|---|
| maxy | 0.7991 | 0.7978 | 0.7958 |
| expdecay | 0.9386 | 0.9381 | 0.9377 |
| mean100 | 0.9527 | 0.9523 | 0.9526 |

| Scorer | Difference (same seeds) | Mean | 95% interval | Better on |
|---|---|---|---|---|
| maxy | cyclic_permfmt - cyclic (seeds 1) | +0.0000 | -0.0000 to +0.0000 | 22 of 41 |
| maxy | perm24 - cyclic (seeds 1,2,3) | -0.0033 | -0.0061 to -0.0004 | 13 of 41 |
| expdecay | cyclic_permfmt - cyclic (seeds 1) | +0.0000 | -0.0000 to +0.0000 | 21 of 41 |
| expdecay | perm24 - cyclic (seeds 1,2,3) | -0.0009 | -0.0021 to +0.0001 | 15 of 41 |
| mean100 | cyclic_permfmt - cyclic (seeds 1) | -0.0000 | -0.0000 to +0.0000 | 19 of 41 |
| mean100 | perm24 - cyclic (seeds 1,2,3) | -0.0001 | -0.0007 to +0.0005 | 20 of 41 |

## Match lengths (all 500 masks; true pairs, and false pairs among 20,000 random pairs; each arm over its own seeds)

| Arm | Pairs | Mean y | Mean max y | Share of y >= 14 |
|---|---|---|---|---|
| cyclic | true | 6.841 | 26.73 | 0.0315 |
| cyclic | false | 6.165 | 10.98 | 0.0001 |
| cyclic_permfmt | true | 6.841 | 26.74 | 0.0315 |
| cyclic_permfmt | false | 6.166 | 10.98 | 0.0001 |
| perm24 | true | 6.846 | 26.77 | 0.0320 |
| perm24 | false | 6.162 | 10.96 | 0.0001 |

Gap in mean y (true minus false), cyclic_permfmt minus cyclic: -0.0000 (-0.0000 to -0.0000), larger on 13 of 41 data sets.
Gap in mean y (true minus false), perm24 minus cyclic: +0.0092 (+0.0078 to +0.0104), larger on 40 of 41 data sets.
