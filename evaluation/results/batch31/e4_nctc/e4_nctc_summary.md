# E4 on NCTC sets: edit-tolerant match length (Aqua, batch 31)

Gain = AUPRC(tolerant) minus AUPRC(exact), same sketches; mean over the 15 NCTC data sets finished: NCTC129, NCTC204, NCTC235, NCTC1080, NCTC1936, NCTC2218, NCTC2366, NCTC2669, NCTC3046, NCTC3166, NCTC3168, NCTC3438, NCTC3750, NCTC3761, NCTC4001.
Written by `evaluation/e4_nctc_summary.py`.

| scorer | pool | variant | exact AUPRC | tolerant AUPRC | mean gain | min | max | sets |
|---|---|---|---|---|---|---|---|---|
| count_y14 | all_pairs | tol_min0 | 0.943 | 0.974 | +0.0317 | +0.0194 | +0.0500 | 15 |
| count_y14 | pipeline_a5 | tol_min0 | 0.907 | 0.922 | +0.0145 | +0.0074 | +0.0233 | 15 |
| expdecay_0.02_all | all_pairs | tol_min0 | 0.957 | 0.970 | +0.0129 | +0.0090 | +0.0217 | 15 |
| expdecay_0.02_all | pipeline_a5 | tol_min0 | 0.914 | 0.918 | +0.0037 | +0.0023 | +0.0060 | 15 |
| expdecay_0.1_top100 | all_pairs | tol_min0 | 0.948 | 0.959 | +0.0104 | +0.0054 | +0.0158 | 15 |
| expdecay_0.1_top100 | pipeline_a5 | tol_min0 | 0.903 | 0.908 | +0.0055 | +0.0023 | +0.0094 | 15 |
| maxy | all_pairs | tol_min0 | 0.823 | 0.810 | -0.0132 | -0.0375 | +0.0248 | 15 |
| maxy | pipeline_a5 | tol_min0 | 0.794 | 0.787 | -0.0075 | -0.0179 | +0.0139 | 15 |
| count_y14 | all_pairs | tol_min4 | 0.943 | 0.972 | +0.0295 | +0.0185 | +0.0473 | 15 |
| count_y14 | pipeline_a5 | tol_min4 | 0.907 | 0.920 | +0.0133 | +0.0067 | +0.0213 | 15 |
| expdecay_0.02_all | all_pairs | tol_min4 | 0.957 | 0.970 | +0.0128 | +0.0090 | +0.0212 | 15 |
| expdecay_0.02_all | pipeline_a5 | tol_min4 | 0.914 | 0.918 | +0.0038 | +0.0023 | +0.0060 | 15 |
| expdecay_0.1_top100 | all_pairs | tol_min4 | 0.948 | 0.959 | +0.0105 | +0.0055 | +0.0163 | 15 |
| expdecay_0.1_top100 | pipeline_a5 | tol_min4 | 0.903 | 0.908 | +0.0057 | +0.0025 | +0.0098 | 15 |
| maxy | all_pairs | tol_min4 | 0.823 | 0.812 | -0.0106 | -0.0327 | +0.0245 | 15 |
| maxy | pipeline_a5 | tol_min4 | 0.794 | 0.790 | -0.0039 | -0.0152 | +0.0149 | 15 |
| count_y14 | all_pairs | tol_min8 | 0.943 | 0.964 | +0.0213 | +0.0133 | +0.0353 | 15 |
| count_y14 | pipeline_a5 | tol_min8 | 0.907 | 0.916 | +0.0090 | +0.0045 | +0.0154 | 15 |
| expdecay_0.02_all | all_pairs | tol_min8 | 0.957 | 0.964 | +0.0076 | +0.0053 | +0.0137 | 15 |
| expdecay_0.02_all | pipeline_a5 | tol_min8 | 0.914 | 0.915 | +0.0011 | -0.0002 | +0.0031 | 15 |
| expdecay_0.1_top100 | all_pairs | tol_min8 | 0.948 | 0.957 | +0.0083 | +0.0044 | +0.0128 | 15 |
| expdecay_0.1_top100 | pipeline_a5 | tol_min8 | 0.903 | 0.907 | +0.0048 | +0.0014 | +0.0092 | 15 |
| maxy | all_pairs | tol_min8 | 0.823 | 0.816 | -0.0073 | -0.0256 | +0.0223 | 15 |
| maxy | pipeline_a5 | tol_min8 | 0.794 | 0.796 | +0.0020 | -0.0108 | +0.0167 | 15 |
