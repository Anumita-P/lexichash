# Mask-count sweep (nested masks)

41 data sets, seeds [1, 2, 3], cyclic masks, max_k 32, min_k 14, no rc, pool: all pairs with max y >= 14 over the n masks. AUPRC averaged over seeds per data set, then over data sets. The first n masks of a 1000-mask set are used for count n.

## Mean AUPRC

| Scorer | 100 masks | 250 masks | 500 masks | 750 masks | 1000 masks |
|---|---|---|---|---|---|
| maxy | 0.7038 | 0.7825 | 0.7991 | 0.7980 | 0.7954 |
| expdecay | 0.8158 | 0.9165 | 0.9386 | 0.9406 | 0.9400 |
| mean100 | 0.7822 | 0.9118 | 0.9527 | 0.9609 | 0.9652 |
| expdecay_top20 | 0.8156 | 0.9165 | 0.9386 | 0.9406 | 0.9400 |
| mean_top20 | 0.8200 | 0.9252 | 0.9527 | 0.9592 | 0.9618 |

## Paired differences (95 % bootstrap interval over data sets; better on n of 41)

| Scorer | Comparison | Mean | 95 % interval | Better on |
|---|---|---|---|---|
| maxy | 250 minus 100 | +0.0788 | +0.0680 to +0.0899 | 41 |
| maxy | 500 minus 250 | +0.0166 | +0.0113 to +0.0222 | 36 |
| maxy | 750 minus 500 | -0.0011 | -0.0038 to +0.0013 | 17 |
| maxy | 1000 minus 750 | -0.0025 | -0.0042 to -0.0010 | 15 |
| maxy | 500 minus 100 | +0.0954 | +0.0799 to +0.1119 | 41 |
| maxy | 1000 minus 500 | -0.0037 | -0.0076 to +0.0000 | 15 |
| expdecay | 250 minus 100 | +0.1007 | +0.0905 to +0.1114 | 41 |
| expdecay | 500 minus 250 | +0.0221 | +0.0183 to +0.0265 | 41 |
| expdecay | 750 minus 500 | +0.0020 | +0.0008 to +0.0034 | 31 |
| expdecay | 1000 minus 750 | -0.0006 | -0.0013 to +0.0000 | 11 |
| expdecay | 500 minus 100 | +0.1228 | +0.1090 to +0.1375 | 41 |
| expdecay | 1000 minus 500 | +0.0014 | -0.0003 to +0.0033 | 26 |
| mean100 | 250 minus 100 | +0.1296 | +0.1176 to +0.1418 | 41 |
| mean100 | 500 minus 250 | +0.0409 | +0.0348 to +0.0474 | 41 |
| mean100 | 750 minus 500 | +0.0082 | +0.0068 to +0.0097 | 41 |
| mean100 | 1000 minus 750 | +0.0043 | +0.0034 to +0.0052 | 41 |
| mean100 | 500 minus 100 | +0.1705 | +0.1530 to +0.1888 | 41 |
| mean100 | 1000 minus 500 | +0.0125 | +0.0103 to +0.0148 | 41 |
| expdecay_top20 | 250 minus 100 | +0.1009 | +0.0905 to +0.1115 | 41 |
| expdecay_top20 | 500 minus 250 | +0.0221 | +0.0183 to +0.0264 | 41 |
| expdecay_top20 | 750 minus 500 | +0.0020 | +0.0008 to +0.0033 | 31 |
| expdecay_top20 | 1000 minus 750 | -0.0006 | -0.0013 to +0.0000 | 11 |
| expdecay_top20 | 500 minus 100 | +0.1230 | +0.1091 to +0.1381 | 41 |
| expdecay_top20 | 1000 minus 500 | +0.0014 | -0.0004 to +0.0033 | 26 |
| mean_top20 | 250 minus 100 | +0.1053 | +0.0952 to +0.1163 | 41 |
| mean_top20 | 500 minus 250 | +0.0275 | +0.0236 to +0.0317 | 41 |
| mean_top20 | 750 minus 500 | +0.0065 | +0.0054 to +0.0078 | 41 |
| mean_top20 | 1000 minus 750 | +0.0026 | +0.0021 to +0.0031 | 41 |
| mean_top20 | 500 minus 100 | +0.1327 | +0.1186 to +0.1480 | 41 |
| mean_top20 | 1000 minus 500 | +0.0091 | +0.0075 to +0.0109 | 41 |

## Seed-to-seed spread (standard deviation of AUPRC over the 3 seeds, mean over data sets)

| Scorer | 100 | 250 | 500 | 750 | 1000 |
|---|---|---|---|---|---|
| maxy | 0.0134 | 0.0088 | 0.0090 | 0.0072 | 0.0068 |
| expdecay | 0.0082 | 0.0041 | 0.0032 | 0.0028 | 0.0024 |
| mean100 | 0.0092 | 0.0037 | 0.0021 | 0.0015 | 0.0012 |
| expdecay_top20 | 0.0082 | 0.0041 | 0.0032 | 0.0028 | 0.0024 |
| mean_top20 | 0.0076 | 0.0034 | 0.0021 | 0.0015 | 0.0013 |

## Gain from more masks by data-set group (mean100 and maxy)

Groups split at the median: GC content of the reads, and AUPRC at 500 masks (same scorer).

| Scorer | Group | Sets | AUPRC at 500 | 500 minus 100 | 1000 minus 500 |
|---|---|---|---|---|---|
| mean100 | GC low (<= 0.421) | 21 | 0.9543 | +0.1422 | +0.0091 |
| mean100 | GC high (> 0.421) | 20 | 0.9510 | +0.2002 | +0.0160 |
| mean100 | AUPRC at 500 low (<= 0.957) | 21 | 0.9386 | +0.2037 | +0.0153 |
| mean100 | AUPRC at 500 high (> 0.957) | 20 | 0.9675 | +0.1356 | +0.0095 |
| maxy | GC low (<= 0.421) | 21 | 0.8109 | +0.0759 | -0.0044 |
| maxy | GC high (> 0.421) | 20 | 0.7868 | +0.1157 | -0.0029 |
| maxy | AUPRC at 500 low (<= 0.833) | 21 | 0.7320 | +0.0825 | -0.0071 |
| maxy | AUPRC at 500 high (> 0.833) | 20 | 0.8696 | +0.1088 | -0.0002 |

mean100: Spearman correlation of the gain 500 minus 100 with GC 0.47 (p 0.0018), with AUPRC at 500 -0.73 (p 6e-08).
maxy: Spearman correlation of the gain 500 minus 100 with GC 0.27 (p 0.087), with AUPRC at 500 0.30 (p 0.054).

## C++ runs with n masks (alpha 5, seed 1; NCTC1080, NCTC3046, NCTC74, NCTC92; n_cpu as run)

| Masks | wall_s | max_rss_mb | a5_auprc_maxy | a5_auprc_expdecay | a5_auprc_mean100 | a5_auprc_expdecay_top20 | a5_auprc_mean_top20 | true pairs in pool |
|---|---|---|---|---|---|---|---|---|
| 100 | 5.1 | 28.0 | 0.753 | 0.818 | 0.788 | 0.818 | 0.818 | 0.844 |
| 250 | 12.3 | 32.3 | 0.844 | 0.913 | 0.914 | 0.913 | 0.919 | 0.938 |
| 500 | 24.0 | 42.1 | 0.873 | 0.942 | 0.952 | 0.942 | 0.952 | 0.969 |
| 750 | 36.6 | 52.2 | 0.879 | 0.948 | 0.960 | 0.948 | 0.960 | 0.976 |
| 1000 | 48.9 | 62.0 | 0.877 | 0.949 | 0.963 | 0.949 | 0.963 | 0.979 |
