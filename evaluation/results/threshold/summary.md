# U1: rankings at truth thresholds 0.1, 0.2 and 0.3 (41 NCTC data sets, all pairs)

Written by `evaluation/threshold_summary.py` from `evaluation/threshold_rescore.py` output. One mask seed (1) and one run per
method, so the 0.2 column differs slightly from the baseline table (3 seeds for ours). True pairs per set, mean: 59909 at 0.1, 52214 at 0.2, 45729 at 0.3.

## Mean AUPRC

| method | sketch | 0.1 | 0.2 | 0.3 |
|---|---|---|---|---|
| authors' LexicHash (max y) | 100 | 0.712 | 0.703 | 0.667 |
| authors' LexicHash (max y) | 500 | 0.838 | 0.796 | 0.736 |
| Mash k=12 | 100 | 0.713 | 0.746 | 0.747 |
| Mash k=12 | 500 | 0.939 | 0.947 | 0.929 |
| Mash k=12 | 1000 | 0.964 | 0.963 | 0.944 |
| minimap2 ava-pb | - | 0.987 | 0.990 | 0.988 |
| ours, count of y >= 14 | 100 | 0.723 | 0.743 | 0.734 |
| ours, count of y >= 14 | 500 | 0.933 | 0.933 | 0.912 |
| ours, exp-decay (0.02, all masks) | 100 | 0.741 | 0.777 | 0.783 |
| ours, exp-decay (0.02, all masks) | 500 | 0.948 | 0.951 | 0.929 |
| ours, exp-decay (0.1, top 100) | 100 | 0.837 | 0.854 | 0.838 |
| ours, exp-decay (0.1, top 100) | 500 | 0.955 | 0.942 | 0.907 |
| ours, max y | 100 | 0.733 | 0.719 | 0.680 |
| ours, max y | 500 | 0.843 | 0.799 | 0.739 |
| ours, mean of top 100 | 100 | 0.568 | 0.608 | 0.628 |
| ours, mean of top 100 | 500 | 0.926 | 0.940 | 0.927 |

## Ranking within each sketch size (best first)

- 100 per read, theta 0.1: ours, exp-decay (0.1, top 100) 0.837 > ours, exp-decay (0.02, all masks) 0.741 > ours, max y 0.733 > ours, count of y >= 14 0.723 > Mash k=12 0.713 > authors' LexicHash (max y) 0.712 > ours, mean of top 100 0.568
- 100 per read, theta 0.2: ours, exp-decay (0.1, top 100) 0.854 > ours, exp-decay (0.02, all masks) 0.777 > Mash k=12 0.746 > ours, count of y >= 14 0.743 > ours, max y 0.719 > authors' LexicHash (max y) 0.703 > ours, mean of top 100 0.608
- 100 per read, theta 0.3: ours, exp-decay (0.1, top 100) 0.838 > ours, exp-decay (0.02, all masks) 0.783 > Mash k=12 0.747 > ours, count of y >= 14 0.734 > ours, max y 0.680 > authors' LexicHash (max y) 0.667 > ours, mean of top 100 0.628
- 500 per read, theta 0.1: ours, exp-decay (0.1, top 100) 0.955 > ours, exp-decay (0.02, all masks) 0.948 > Mash k=12 0.939 > ours, count of y >= 14 0.933 > ours, mean of top 100 0.926 > ours, max y 0.843 > authors' LexicHash (max y) 0.838
- 500 per read, theta 0.2: ours, exp-decay (0.02, all masks) 0.951 > Mash k=12 0.947 > ours, exp-decay (0.1, top 100) 0.942 > ours, mean of top 100 0.940 > ours, count of y >= 14 0.933 > ours, max y 0.799 > authors' LexicHash (max y) 0.796
- 500 per read, theta 0.3: ours, exp-decay (0.02, all masks) 0.929 > Mash k=12 0.929 > ours, mean of top 100 0.927 > ours, count of y >= 14 0.912 > ours, exp-decay (0.1, top 100) 0.907 > ours, max y 0.739 > authors' LexicHash (max y) 0.736

## Paired differences (first minus second)

| first | second | theta | mean | 95 % interval | first better on |
|---|---|---|---|---|---|
| ours, exp-decay (0.1, top 100) (100) | Mash k=12 (100) | 0.1 | +0.125 | +0.112 to +0.138 | 41 of 41 |
| ours, exp-decay (0.1, top 100) (100) | Mash k=12 (100) | 0.2 | +0.107 | +0.095 to +0.121 | 41 of 41 |
| ours, exp-decay (0.1, top 100) (100) | Mash k=12 (100) | 0.3 | +0.091 | +0.079 to +0.104 | 41 of 41 |
| ours, exp-decay (0.1, top 100) (100) | authors' LexicHash (max y) (100) | 0.1 | +0.126 | +0.108 to +0.146 | 41 of 41 |
| ours, exp-decay (0.1, top 100) (100) | authors' LexicHash (max y) (100) | 0.2 | +0.150 | +0.133 to +0.170 | 41 of 41 |
| ours, exp-decay (0.1, top 100) (100) | authors' LexicHash (max y) (100) | 0.3 | +0.171 | +0.155 to +0.189 | 41 of 41 |
| ours, exp-decay (0.02, all masks) (500) | Mash k=12 (500) | 0.1 | +0.009 | +0.003 to +0.016 | 28 of 41 |
| ours, exp-decay (0.02, all masks) (500) | Mash k=12 (500) | 0.2 | +0.004 | -0.001 to +0.011 | 19 of 41 |
| ours, exp-decay (0.02, all masks) (500) | Mash k=12 (500) | 0.3 | +0.000 | -0.005 to +0.009 | 12 of 41 |
| ours, exp-decay (0.1, top 100) (500) | Mash k=12 (500) | 0.1 | +0.015 | +0.007 to +0.025 | 30 of 41 |
| ours, exp-decay (0.1, top 100) (500) | Mash k=12 (500) | 0.2 | -0.005 | -0.012 to +0.004 | 9 of 41 |
| ours, exp-decay (0.1, top 100) (500) | Mash k=12 (500) | 0.3 | -0.022 | -0.029 to -0.013 | 4 of 41 |
| Mash k=12 (1000) | ours, exp-decay (0.02, all masks) (500) | 0.1 | +0.016 | +0.010 to +0.020 | 39 of 41 |
| Mash k=12 (1000) | ours, exp-decay (0.02, all masks) (500) | 0.2 | +0.013 | +0.006 to +0.017 | 39 of 41 |
| Mash k=12 (1000) | ours, exp-decay (0.02, all masks) (500) | 0.3 | +0.014 | +0.006 to +0.020 | 39 of 41 |
| minimap2 ava-pb (-) | ours, exp-decay (0.02, all masks) (500) | 0.1 | +0.039 | +0.034 to +0.044 | 41 of 41 |
| minimap2 ava-pb (-) | ours, exp-decay (0.02, all masks) (500) | 0.2 | +0.039 | +0.035 to +0.044 | 41 of 41 |
| minimap2 ava-pb (-) | ours, exp-decay (0.02, all masks) (500) | 0.3 | +0.059 | +0.054 to +0.065 | 41 of 41 |
| ours, max y (500) | authors' LexicHash (max y) (500) | 0.1 | +0.005 | -0.000 to +0.010 | 25 of 41 |
| ours, max y (500) | authors' LexicHash (max y) (500) | 0.2 | +0.003 | -0.002 to +0.009 | 22 of 41 |
| ours, max y (500) | authors' LexicHash (max y) (500) | 0.3 | +0.003 | -0.001 to +0.008 | 25 of 41 |
