# Simulated reads: depth against genome (batch 43)

Reads as sequenced, strand-aware scoring, 500 masks, mask seeds 1-3; mean over genomes of the mean over 3 simulation seeds; AUPRC with theta >= 0.2. Range: lowest and highest genome. Written by `evaluation/compare_sim_depth.py`.

| Group | Sets | Genomes | Reads per set | True pairs per read | Opposite-strand share |
|---|---|---|---|---|---|
| bacteria, depth 3 | 12 | 4 | 1097 | 1.93 | 50.4% |
| bacteria, depth 1 | 12 | 4 | 366 | 0.64 | 52.2% |
| P. falciparum, depth 1 | 3 | 1 | 1899 | 0.62 | 51.3% |

## all pairs

| Score | bacteria, depth 3 | bacteria, depth 1 | P. falciparum, depth 1 |
|---|---|---|---|
| max y (original) | 0.609 (0.571-0.631) | 0.621 (0.567-0.686) | 0.082 |
| exp-decay 0.1, top 100 (default) | 0.798 (0.776-0.822) | 0.799 (0.776-0.852) | 0.634 |
| mean of top 100 | 0.762 (0.719-0.797) | 0.769 (0.731-0.824) | 0.660 |
| exp-decay 0.02, all masks | 0.790 (0.764-0.820) | 0.793 (0.768-0.848) | 0.689 |

## candidate pool, alpha 5

| Score | bacteria, depth 3 | bacteria, depth 1 | P. falciparum, depth 1 |
|---|---|---|---|
| max y (original) | 0.600 (0.561-0.622) | 0.620 (0.566-0.685) | 0.072 |
| exp-decay 0.1, top 100 (default) | 0.744 (0.726-0.772) | 0.779 (0.759-0.838) | 0.400 |
| mean of top 100 | 0.770 (0.738-0.800) | 0.794 (0.767-0.847) | 0.419 |
| exp-decay 0.02, all masks | 0.768 (0.741-0.797) | 0.799 (0.775-0.852) | 0.419 |

Share of true pairs in the pool: bacteria, depth 3 86.3%; bacteria, depth 1 92.0%; P. falciparum, depth 1 46.4%

## candidate pool, alpha 10

| Score | bacteria, depth 3 | bacteria, depth 1 | P. falciparum, depth 1 |
|---|---|---|---|
| max y (original) | - | 0.621 (0.566-0.685) | - |
| exp-decay 0.1, top 100 (default) | - | 0.790 (0.767-0.847) | - |
| mean of top 100 | - | 0.796 (0.771-0.846) | - |
| exp-decay 0.02, all masks | - | 0.805 (0.785-0.856) | - |

Share of true pairs in the pool: bacteria, depth 1 94.4%

## candidate pool, alpha 20

| Score | bacteria, depth 3 | bacteria, depth 1 | P. falciparum, depth 1 |
|---|---|---|---|
| max y (original) | - | 0.621 (0.567-0.685) | - |
| exp-decay 0.1, top 100 (default) | - | 0.794 (0.770-0.849) | - |
| mean of top 100 | - | 0.795 (0.765-0.846) | - |
| exp-decay 0.02, all masks | - | 0.806 (0.785-0.857) | - |

Share of true pairs in the pool: bacteria, depth 1 95.4%

## Per genome (all pairs)

| Genome | Depth | max y (original) | exp-decay 0.1, top 100 (default) | mean of top 100 | exp-decay 0.02, all masks |
|---|---|---|---|---|---|
| pfalciparum_3d7 | depth 1 | 0.082 | 0.634 | 0.660 | 0.689 |
| bsubtilis_168 | depth 1 | 0.634 | 0.776 | 0.762 | 0.777 |
| ecoli_k12 | depth 1 | 0.567 | 0.777 | 0.760 | 0.780 |
| paeruginosa_pao1 | depth 1 | 0.598 | 0.791 | 0.731 | 0.768 |
| saureus_nctc8325 | depth 1 | 0.686 | 0.852 | 0.824 | 0.848 |
| bsubtilis_168 | depth 3 | 0.628 | 0.776 | 0.752 | 0.773 |
| ecoli_k12 | depth 3 | 0.571 | 0.795 | 0.779 | 0.802 |
| paeruginosa_pao1 | depth 3 | 0.607 | 0.798 | 0.719 | 0.764 |
| saureus_nctc8325 | depth 3 | 0.631 | 0.822 | 0.797 | 0.820 |
