# Simulated-read reverse-complement test (PBSIM3, exact truth)

12 simulated data sets (genome x simulation seed): bsubtilis_168_s1, bsubtilis_168_s2, bsubtilis_168_s3, ecoli_k12_s1, ecoli_k12_s2, ecoli_k12_s3, paeruginosa_pao1_s1, paeruginosa_pao1_s2, paeruginosa_pao1_s3, saureus_nctc8325_s1, saureus_nctc8325_s2, saureus_nctc8325_s3.

Reads per set 680-1555 (mean 1097); true pairs (theta >= 0.2) 1288-2995; share of true pairs on opposite strands 50.4% (mean; the single-strand control copy has 0%).

Mean AUPRC over the data sets. 'mixed' = reads as sequenced (both strands); 'fwd' = the same reads turned to the reference strand.


## Pool pipeline_a5

| data | setting | maxy | expdecay (0.1, top 100) | mean top 100 |
|---|---|---|---|---|
| mixed | no_rc | 0.277 | 0.361 | 0.347 |
| mixed | rc_fwd_rows_only | 0.444 | 0.531 | 0.547 |
| mixed | rc_strand_aware | 0.600 | 0.744 | 0.770 |
| fwd | no_rc | 0.594 | 0.726 | 0.717 |
| fwd | rc_fwd_rows_only | 0.628 | 0.752 | 0.751 |
| fwd | rc_strand_aware | 0.600 | 0.744 | 0.770 |

Effect of the rc setting inside each data type, paired over data sets (AUPRC difference; n positive / n):

| data | scorer | rc_strand_aware - no_rc | rc_fwd_rows_only - no_rc |
|---|---|---|---|
| mixed | maxy | +0.323 (12/12) | +0.167 (12/12) |
| mixed | expdecay | +0.383 (12/12) | +0.170 (12/12) |
| mixed | meantop100 | +0.422 (12/12) | +0.200 (12/12) |
| fwd | maxy | +0.006 (7/12) | +0.034 (12/12) |
| fwd | expdecay | +0.018 (9/12) | +0.027 (12/12) |
| fwd | meantop100 | +0.053 (12/12) | +0.033 (12/12) |

## Pool all_pairs

| data | setting | maxy | expdecay (0.1, top 100) | mean top 100 |
|---|---|---|---|---|
| mixed | no_rc | 0.280 | 0.383 | 0.280 |
| mixed | rc_fwd_rows_only | 0.280 | 0.383 | 0.280 |
| mixed | rc_strand_aware | 0.609 | 0.798 | 0.762 |
| fwd | no_rc | 0.604 | 0.777 | 0.580 |
| fwd | rc_fwd_rows_only | 0.604 | 0.777 | 0.580 |
| fwd | rc_strand_aware | 0.609 | 0.798 | 0.762 |

Effect of the rc setting inside each data type, paired over data sets (AUPRC difference; n positive / n):

| data | scorer | rc_strand_aware - no_rc | rc_fwd_rows_only - no_rc |
|---|---|---|---|
| mixed | maxy | +0.329 (12/12) | +0.000 (0/12) |
| mixed | expdecay | +0.415 (12/12) | +0.000 (0/12) |
| mixed | meantop100 | +0.482 (12/12) | +0.000 (0/12) |
| fwd | maxy | +0.005 (7/12) | +0.000 (0/12) |
| fwd | expdecay | +0.021 (9/12) | +0.000 (0/12) |
| fwd | meantop100 | +0.182 (12/12) | +0.000 (0/12) |

Note: with rc_strand_aware the 'mixed' and 'fwd' numbers should be identical (the score does not depend on which strand a read was written in); a difference would mean a bug.

