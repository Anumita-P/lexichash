# Scorers across data types (mean AUPRC)

## Pool all_pairs

| Data (sets) | max y (original) | exp-decay 0.1, top 100 (default) | mean of top 100 | exp-decay 0.02, all masks | exp-decay 0.01, all masks | count of y >= 14 | likelihood |
|---|---|---|---|---|---|---|---|
| NCTC CLR (41) | 0.799 | 0.941 | 0.939 | 0.950 | 0.936 | 0.932 | 0.832 |
| HiFi E. coli (3) | 0.469 | 0.790 | 0.791 | 0.992 | 0.992 | 0.992 | 0.992 |
| Nanopore E. coli (3) | 0.670 | 0.912 | 0.941 | 0.935 | 0.939 | 0.946 | 0.876 |
| simulated bacteria (12) | 0.609 | 0.798 | 0.762 | 0.790 | 0.731 | 0.749 | 0.637 |
| simulated P. falciparum (3) | 0.082 | 0.634 | 0.660 | 0.689 | 0.642 | 0.605 | 0.137 |

## Pool pipeline_a5

| Data (sets) | max y (original) | exp-decay 0.1, top 100 (default) | mean of top 100 | exp-decay 0.02, all masks | exp-decay 0.01, all masks | count of y >= 14 | likelihood |
|---|---|---|---|---|---|---|---|
| NCTC CLR (41) | 0.776 | 0.899 | 0.914 | 0.912 | 0.912 | 0.902 | 0.810 |
| HiFi E. coli (3) | 0.555 | 0.591 | 0.591 | 0.656 | 0.656 | 0.656 | 0.656 |
| Nanopore E. coli (3) | 0.467 | 0.566 | 0.577 | 0.575 | 0.576 | 0.579 | 0.555 |
| simulated bacteria (12) | 0.600 | 0.744 | 0.770 | 0.768 | 0.765 | 0.741 | 0.626 |
| simulated P. falciparum (3) | 0.072 | 0.400 | 0.419 | 0.419 | 0.416 | 0.406 | 0.126 |

