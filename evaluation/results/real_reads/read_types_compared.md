# Read-set groups compared

- HiFi E. coli: 3 sets (ecoli_hifi_w1, ecoli_hifi_w2, ecoli_hifi_w3), 3 mask seeds per set
- Nanopore E. coli: 3 sets (ecoli_ont_w1, ecoli_ont_w2, ecoli_ont_w3), 3 mask seeds per set
- simulated bacteria: 12 sets (bsubtilis_168_s1, bsubtilis_168_s2, bsubtilis_168_s3, ecoli_k12_s1, ecoli_k12_s2, ecoli_k12_s3, paeruginosa_pao1_s1, paeruginosa_pao1_s2, paeruginosa_pao1_s3, saureus_nctc8325_s1, saureus_nctc8325_s2, saureus_nctc8325_s3), 3 mask seeds per set
- simulated P. falciparum: 3 sets (pfalciparum_3d7_s1, pfalciparum_3d7_s2, pfalciparum_3d7_s3), 3 mask seeds per set

## AUPRC, reads as sequenced (mixed strands), strand-aware rc (mean; min-max over sets and mask seeds)

| Group | Pool | maxy | expdecay (0.1, top 100) | mean top 100 |
|---|---|---|---|---|
| HiFi E. coli | pipeline_a5 | 0.555 (0.441-0.621) | 0.591 (0.478-0.649) | 0.591 (0.478-0.649) |
| HiFi E. coli | all_pairs | 0.469 (0.407-0.568) | 0.790 (0.709-0.834) | 0.791 (0.709-0.834) |
| Nanopore E. coli | pipeline_a5 | 0.467 (0.383-0.515) | 0.566 (0.490-0.606) | 0.577 (0.502-0.616) |
| Nanopore E. coli | all_pairs | 0.670 (0.611-0.709) | 0.912 (0.871-0.934) | 0.941 (0.905-0.961) |
| simulated bacteria | pipeline_a5 | 0.600 (0.525-0.644) | 0.744 (0.706-0.781) | 0.770 (0.728-0.810) |
| simulated bacteria | all_pairs | 0.609 (0.536-0.652) | 0.798 (0.758-0.832) | 0.762 (0.710-0.807) |
| simulated P. falciparum | pipeline_a5 | 0.072 (0.036-0.112) | 0.400 (0.334-0.474) | 0.419 (0.349-0.491) |
| simulated P. falciparum | all_pairs | 0.082 (0.047-0.120) | 0.634 (0.603-0.676) | 0.660 (0.631-0.694) |

## Share of true pairs that reach the pool (recall_scored; maxy rows)

| Group | Pool | Data | no_rc | rc_fwd_rows_only | rc_strand_aware |
|---|---|---|---|---|---|
| HiFi E. coli | pipeline_a5 | mixed | 0.501 | 0.653 | 0.653 |
| HiFi E. coli | pipeline_a5 | fwd | 0.660 | 0.653 | 0.653 |
| HiFi E. coli | all_pairs | mixed | 1.000 | 1.000 | 1.000 |
| HiFi E. coli | all_pairs | fwd | 1.000 | 1.000 | 1.000 |
| Nanopore E. coli | pipeline_a5 | mixed | 0.479 | 0.585 | 0.585 |
| Nanopore E. coli | pipeline_a5 | fwd | 0.598 | 0.585 | 0.585 |
| Nanopore E. coli | all_pairs | mixed | 1.000 | 1.000 | 1.000 |
| Nanopore E. coli | all_pairs | fwd | 1.000 | 1.000 | 1.000 |
| simulated bacteria | pipeline_a5 | mixed | 0.421 | 0.863 | 0.863 |
| simulated bacteria | pipeline_a5 | fwd | 0.824 | 0.863 | 0.863 |
| simulated bacteria | all_pairs | mixed | 1.000 | 1.000 | 1.000 |
| simulated bacteria | all_pairs | fwd | 1.000 | 1.000 | 1.000 |
| simulated P. falciparum | pipeline_a5 | mixed | 0.263 | 0.464 | 0.464 |
| simulated P. falciparum | pipeline_a5 | fwd | 0.536 | 0.464 | 0.464 |
| simulated P. falciparum | all_pairs | mixed | 1.000 | 1.000 | 1.000 |
| simulated P. falciparum | all_pairs | fwd | 1.000 | 1.000 | 1.000 |
