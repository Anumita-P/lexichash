# E4 on NCTC sets: edit-tolerant match length (Aqua, batch 31)

Gain = AUPRC(tolerant) minus AUPRC(exact), same sketches; mean over the 41 NCTC data sets finished: NCTC74, NCTC86, NCTC92, NCTC129, NCTC204, NCTC235, NCTC418, NCTC1080, NCTC1936, NCTC2218, NCTC2366, NCTC2669, NCTC3046, NCTC3166, NCTC3168, NCTC3438, NCTC3750, NCTC3761, NCTC4001, NCTC4133, NCTC4136, NCTC4137, NCTC4163, NCTC4168, NCTC4169, NCTC4174, NCTC4199, NCTC4444, NCTC4450, NCTC4669, NCTC4671, NCTC4672, NCTC4673, NCTC4675, NCTC4725, NCTC4840, NCTC5046, NCTC5047, NCTC5050, NCTC5051, NCTC5052.
Written by `evaluation/e4_nctc_summary.py`.

| scorer | pool | variant | exact AUPRC | tolerant AUPRC | mean gain | min | max | sets |
|---|---|---|---|---|---|---|---|---|
| count_y14 | all_pairs | tol_min0 | 0.932 | 0.970 | +0.0383 | +0.0174 | +0.0874 | 41 |
| count_y14 | pipeline_a5 | tol_min0 | 0.902 | 0.920 | +0.0180 | +0.0059 | +0.0435 | 41 |
| expdecay_0.02_all | all_pairs | tol_min0 | 0.950 | 0.966 | +0.0158 | +0.0066 | +0.0464 | 41 |
| expdecay_0.02_all | pipeline_a5 | tol_min0 | 0.912 | 0.917 | +0.0045 | +0.0021 | +0.0113 | 41 |
| expdecay_0.1_top100 | all_pairs | tol_min0 | 0.941 | 0.953 | +0.0121 | +0.0054 | +0.0231 | 41 |
| expdecay_0.1_top100 | pipeline_a5 | tol_min0 | 0.899 | 0.905 | +0.0063 | +0.0023 | +0.0140 | 41 |
| maxy | all_pairs | tol_min0 | 0.799 | 0.786 | -0.0128 | -0.0641 | +0.0445 | 41 |
| maxy | pipeline_a5 | tol_min0 | 0.776 | 0.768 | -0.0077 | -0.0261 | +0.0187 | 41 |
| count_y14 | all_pairs | tol_min4 | 0.932 | 0.967 | +0.0356 | +0.0160 | +0.0825 | 41 |
| count_y14 | pipeline_a5 | tol_min4 | 0.902 | 0.919 | +0.0166 | +0.0055 | +0.0399 | 41 |
| expdecay_0.02_all | all_pairs | tol_min4 | 0.950 | 0.965 | +0.0157 | +0.0065 | +0.0458 | 41 |
| expdecay_0.02_all | pipeline_a5 | tol_min4 | 0.912 | 0.917 | +0.0046 | +0.0021 | +0.0115 | 41 |
| expdecay_0.1_top100 | all_pairs | tol_min4 | 0.941 | 0.953 | +0.0123 | +0.0055 | +0.0241 | 41 |
| expdecay_0.1_top100 | pipeline_a5 | tol_min4 | 0.899 | 0.905 | +0.0065 | +0.0025 | +0.0145 | 41 |
| maxy | all_pairs | tol_min4 | 0.799 | 0.789 | -0.0101 | -0.0581 | +0.0447 | 41 |
| maxy | pipeline_a5 | tol_min4 | 0.776 | 0.772 | -0.0037 | -0.0197 | +0.0210 | 41 |
| count_y14 | all_pairs | tol_min8 | 0.932 | 0.957 | +0.0254 | +0.0115 | +0.0599 | 41 |
| count_y14 | pipeline_a5 | tol_min8 | 0.902 | 0.914 | +0.0114 | +0.0038 | +0.0295 | 41 |
| expdecay_0.02_all | all_pairs | tol_min8 | 0.950 | 0.959 | +0.0090 | +0.0035 | +0.0305 | 41 |
| expdecay_0.02_all | pipeline_a5 | tol_min8 | 0.912 | 0.913 | +0.0013 | -0.0006 | +0.0051 | 41 |
| expdecay_0.1_top100 | all_pairs | tol_min8 | 0.941 | 0.950 | +0.0093 | +0.0044 | +0.0167 | 41 |
| expdecay_0.1_top100 | pipeline_a5 | tol_min8 | 0.899 | 0.904 | +0.0053 | +0.0014 | +0.0113 | 41 |
| maxy | all_pairs | tol_min8 | 0.799 | 0.792 | -0.0069 | -0.0467 | +0.0393 | 41 |
| maxy | pipeline_a5 | tol_min8 | 0.776 | 0.778 | +0.0024 | -0.0114 | +0.0294 | 41 |
