# E4: edit-tolerant y (AUPRC)

Simulated sets (random genome), total error 5 and 15 %, substitution share 20 and 100 %, mask seeds 1 and 2 (summary files of the evaluate step). `exact` is the C++ y; `tol_minN` is y_tol (prefix plus the longest run of substitution, insertion or deletion continuation, counted only if the run is at least N bases). Pools: all_pairs (every pair) and pipeline_a5 (C++ candidates). NCTC was not run for E4.


## scorer expdecay_0.1_top100

| set | pool | exact | tol_min0 | tol_min4 | tol_min8 | gain (min8) |
|---|---|---|---|---|---|---|
| e05_s020 | all_pairs | 0.979 | 0.990 | 0.990 | 0.989 | +0.010 |
| e05_s020 | pipeline_a5 | 0.820 | 0.826 | 0.826 | 0.826 | +0.005 |
| e05_s100 | all_pairs | 0.979 | 0.989 | 0.989 | 0.989 | +0.010 |
| e05_s100 | pipeline_a5 | 0.818 | 0.823 | 0.823 | 0.822 | +0.005 |
| e15_s020 | all_pairs | 0.888 | 0.942 | 0.942 | 0.925 | +0.037 |
| e15_s020 | pipeline_a5 | 0.712 | 0.725 | 0.725 | 0.719 | +0.007 |
| e15_s100 | all_pairs | 0.810 | 0.910 | 0.902 | 0.880 | +0.070 |
| e15_s100 | pipeline_a5 | 0.656 | 0.670 | 0.669 | 0.664 | +0.008 |

## scorer expdecay_0.02_all

| set | pool | exact | tol_min0 | tol_min4 | tol_min8 | gain (min8) |
|---|---|---|---|---|---|---|
| e05_s020 | all_pairs | 0.989 | 0.994 | 0.994 | 0.994 | +0.004 |
| e05_s020 | pipeline_a5 | 0.826 | 0.828 | 0.828 | 0.828 | +0.002 |
| e05_s100 | all_pairs | 0.989 | 0.993 | 0.993 | 0.993 | +0.004 |
| e05_s100 | pipeline_a5 | 0.823 | 0.825 | 0.825 | 0.825 | +0.002 |
| e15_s020 | all_pairs | 0.742 | 0.938 | 0.937 | 0.888 | +0.145 |
| e15_s020 | pipeline_a5 | 0.719 | 0.737 | 0.736 | 0.729 | +0.010 |
| e15_s100 | all_pairs | 0.549 | 0.812 | 0.811 | 0.738 | +0.189 |
| e15_s100 | pipeline_a5 | 0.648 | 0.674 | 0.674 | 0.664 | +0.016 |

## scorer count_y14

| set | pool | exact | tol_min0 | tol_min4 | tol_min8 | gain (min8) |
|---|---|---|---|---|---|---|
| e05_s020 | all_pairs | 0.991 | 0.995 | 0.995 | 0.995 | +0.004 |
| e05_s020 | pipeline_a5 | 0.826 | 0.829 | 0.829 | 0.828 | +0.002 |
| e05_s100 | all_pairs | 0.990 | 0.995 | 0.994 | 0.993 | +0.004 |
| e05_s100 | pipeline_a5 | 0.823 | 0.825 | 0.825 | 0.825 | +0.002 |
| e15_s020 | all_pairs | 0.729 | 0.943 | 0.933 | 0.884 | +0.155 |
| e15_s020 | pipeline_a5 | 0.674 | 0.731 | 0.728 | 0.714 | +0.039 |
| e15_s100 | all_pairs | 0.613 | 0.866 | 0.841 | 0.773 | +0.160 |
| e15_s100 | pipeline_a5 | 0.601 | 0.669 | 0.665 | 0.647 | +0.046 |

## scorer maxy

| set | pool | exact | tol_min0 | tol_min4 | tol_min8 | gain (min8) |
|---|---|---|---|---|---|---|
| e05_s020 | all_pairs | 0.723 | 0.723 | 0.723 | 0.723 | -0.000 |
| e05_s020 | pipeline_a5 | 0.668 | 0.668 | 0.668 | 0.668 | +0.000 |
| e05_s100 | all_pairs | 0.727 | 0.727 | 0.727 | 0.727 | -0.001 |
| e05_s100 | pipeline_a5 | 0.663 | 0.663 | 0.663 | 0.663 | +0.000 |
| e15_s020 | all_pairs | 0.716 | 0.802 | 0.799 | 0.786 | +0.070 |
| e15_s020 | pipeline_a5 | 0.624 | 0.644 | 0.645 | 0.648 | +0.024 |
| e15_s100 | all_pairs | 0.641 | 0.765 | 0.757 | 0.737 | +0.097 |
| e15_s100 | pipeline_a5 | 0.570 | 0.601 | 0.603 | 0.603 | +0.034 |
