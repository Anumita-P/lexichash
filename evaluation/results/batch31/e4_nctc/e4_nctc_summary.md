# E4 on NCTC sets: edit-tolerant match length (Aqua, batch 31)

Gain = AUPRC(tolerant) minus AUPRC(exact), same sketches; mean over the NCTC data sets finished (5 of 41: NCTC1080, NCTC129, NCTC1936, NCTC204, NCTC2218). Other sets were taken out of the queue to free slots and are being resubmitted.

| scorer | pool | variant | exact AUPRC | tolerant AUPRC | mean gain | min | max |
|---|---|---|---|---|---|---|---|
| count_y14 | all_pairs | tol_min0 | 0.941 | 0.976 | +0.0349 | +0.0219 | +0.0500 |
| count_y14 | pipeline_a5 | tol_min0 | 0.921 | 0.939 | +0.0176 | +0.0121 | +0.0233 |
| expdecay_0.02_all | all_pairs | tol_min0 | 0.957 | 0.971 | +0.0139 | +0.0090 | +0.0217 |
| expdecay_0.02_all | pipeline_a5 | tol_min0 | 0.931 | 0.935 | +0.0045 | +0.0029 | +0.0060 |
| expdecay_0.1_top100 | all_pairs | tol_min0 | 0.950 | 0.960 | +0.0105 | +0.0054 | +0.0151 |
| expdecay_0.1_top100 | pipeline_a5 | tol_min0 | 0.918 | 0.925 | +0.0062 | +0.0030 | +0.0094 |
| maxy | all_pairs | tol_min0 | 0.835 | 0.829 | -0.0063 | -0.0260 | +0.0248 |
| maxy | pipeline_a5 | tol_min0 | 0.816 | 0.810 | -0.0065 | -0.0174 | +0.0139 |
| count_y14 | all_pairs | tol_min4 | 0.941 | 0.973 | +0.0324 | +0.0205 | +0.0473 |
| count_y14 | pipeline_a5 | tol_min4 | 0.921 | 0.937 | +0.0161 | +0.0111 | +0.0213 |
| expdecay_0.02_all | all_pairs | tol_min4 | 0.957 | 0.971 | +0.0137 | +0.0090 | +0.0212 |
| expdecay_0.02_all | pipeline_a5 | tol_min4 | 0.931 | 0.935 | +0.0045 | +0.0029 | +0.0060 |
| expdecay_0.1_top100 | all_pairs | tol_min4 | 0.950 | 0.960 | +0.0106 | +0.0055 | +0.0155 |
| expdecay_0.1_top100 | pipeline_a5 | tol_min4 | 0.918 | 0.925 | +0.0064 | +0.0031 | +0.0098 |
| maxy | all_pairs | tol_min4 | 0.835 | 0.831 | -0.0040 | -0.0212 | +0.0245 |
| maxy | pipeline_a5 | tol_min4 | 0.816 | 0.813 | -0.0034 | -0.0114 | +0.0149 |
| count_y14 | all_pairs | tol_min8 | 0.941 | 0.964 | +0.0235 | +0.0159 | +0.0353 |
| count_y14 | pipeline_a5 | tol_min8 | 0.921 | 0.933 | +0.0113 | +0.0077 | +0.0154 |
| expdecay_0.02_all | all_pairs | tol_min8 | 0.957 | 0.966 | +0.0082 | +0.0059 | +0.0137 |
| expdecay_0.02_all | pipeline_a5 | tol_min8 | 0.931 | 0.932 | +0.0015 | +0.0006 | +0.0031 |
| expdecay_0.1_top100 | all_pairs | tol_min8 | 0.950 | 0.958 | +0.0083 | +0.0044 | +0.0115 |
| expdecay_0.1_top100 | pipeline_a5 | tol_min8 | 0.918 | 0.924 | +0.0054 | +0.0023 | +0.0092 |
| maxy | all_pairs | tol_min8 | 0.835 | 0.833 | -0.0015 | -0.0153 | +0.0223 |
| maxy | pipeline_a5 | tol_min8 | 0.816 | 0.818 | +0.0014 | -0.0038 | +0.0167 |

Context (post hoc, these 5 sets only, all pairs): Mash 2.3 k=12 gives 0.960 with 500 hashes and 0.976 with 1,000; minimap2 ava-pb 0.994
(evaluation/results/baselines/summary_long.csv). The tolerant count of y >= 14 (min run 0) reaches 0.976 at 500 masks, against 0.941 exact.
This was not a planned comparison and covers 5 sets; it needs the remaining 36.
