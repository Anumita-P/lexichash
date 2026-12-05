# Simulated-read reverse-complement test (PBSIM3, exact truth)

3 simulated data sets (genome x simulation seed): pfalciparum_3d7_s1, pfalciparum_3d7_s2, pfalciparum_3d7_s3.

Reads per set 1889-1907 (mean 1899); true pairs (theta >= 0.2) 1150-1207; share of true pairs on opposite strands 51.3% (mean; the single-strand control copy has 0%).

Mean AUPRC over the data sets. 'mixed' = reads as sequenced (both strands); 'fwd' = the same reads turned to the reference strand.


## Pool pipeline_a5

| data | setting | maxy | expdecay (0.1, top 100) | mean top 100 |
|---|---|---|---|---|
| mixed | no_rc | 0.031 | 0.204 | 0.206 |
| mixed | rc_fwd_rows_only | 0.049 | 0.192 | 0.210 |
| mixed | rc_strand_aware | 0.072 | 0.400 | 0.419 |
| fwd | no_rc | 0.102 | 0.455 | 0.461 |
| fwd | rc_fwd_rows_only | 0.105 | 0.390 | 0.406 |
| fwd | rc_strand_aware | 0.072 | 0.400 | 0.419 |

Effect of the rc setting inside each data type, paired over data sets (AUPRC difference; n positive / n):

| data | scorer | rc_strand_aware - no_rc | rc_fwd_rows_only - no_rc |
|---|---|---|---|
| mixed | maxy | +0.041 (3/3) | +0.018 (3/3) |
| mixed | expdecay | +0.196 (3/3) | -0.012 (0/3) |
| mixed | meantop100 | +0.213 (3/3) | +0.004 (3/3) |
| fwd | maxy | -0.030 (0/3) | +0.003 (3/3) |
| fwd | expdecay | -0.055 (0/3) | -0.065 (0/3) |
| fwd | meantop100 | -0.042 (0/3) | -0.055 (0/3) |

## Pool all_pairs

| data | setting | maxy | expdecay (0.1, top 100) | mean top 100 |
|---|---|---|---|---|
| mixed | no_rc | 0.033 | 0.259 | 0.225 |
| mixed | rc_fwd_rows_only | 0.033 | 0.259 | 0.225 |
| mixed | rc_strand_aware | 0.082 | 0.634 | 0.660 |
| fwd | no_rc | 0.111 | 0.600 | 0.513 |
| fwd | rc_fwd_rows_only | 0.111 | 0.600 | 0.513 |
| fwd | rc_strand_aware | 0.082 | 0.634 | 0.660 |

Effect of the rc setting inside each data type, paired over data sets (AUPRC difference; n positive / n):

| data | scorer | rc_strand_aware - no_rc | rc_fwd_rows_only - no_rc |
|---|---|---|---|
| mixed | maxy | +0.048 (3/3) | +0.000 (0/3) |
| mixed | expdecay | +0.375 (3/3) | +0.000 (0/3) |
| mixed | meantop100 | +0.435 (3/3) | +0.000 (0/3) |
| fwd | maxy | -0.029 (0/3) | +0.000 (0/3) |
| fwd | expdecay | +0.034 (3/3) | +0.000 (0/3) |
| fwd | meantop100 | +0.147 (3/3) | +0.000 (0/3) |

Note: with rc_strand_aware the 'mixed' and 'fwd' numbers should be identical (the score does not depend on which strand a read was written in); a difference would mean a bug.

