# Simulated-read reverse-complement test (PBSIM3, exact truth)

1 simulated data sets (genome x simulation seed): rnd1_s1.

Reads per set 493-493 (mean 493); true pairs (theta >= 0.2) 1259-1259; share of true pairs on opposite strands 49.4% (mean; the single-strand control copy has 0%).

Mean AUPRC over the data sets. 'mixed' = reads as sequenced (both strands); 'fwd' = the same reads turned to the reference strand.


## Pool pipeline_a5

| data | setting | maxy | expdecay (0.1, top 100) | mean top 100 |
|---|---|---|---|---|
| mixed | no_rc | 0.366 | 0.425 | 0.421 |
| mixed | rc_fwd_rows_only | 0.604 | 0.668 | 0.695 |
| mixed | rc_strand_aware | 0.743 | 0.845 | 0.874 |
| fwd | no_rc | 0.711 | 0.817 | 0.825 |
| fwd | rc_fwd_rows_only | 0.740 | 0.843 | 0.855 |
| fwd | rc_strand_aware | 0.743 | 0.845 | 0.874 |

Effect of the rc setting inside each data type, paired over data sets (AUPRC difference; n positive / n):

| data | scorer | rc_strand_aware - no_rc | rc_fwd_rows_only - no_rc |
|---|---|---|---|
| mixed | maxy | +0.377 (1/1) | +0.237 (1/1) |
| mixed | expdecay | +0.420 (1/1) | +0.244 (1/1) |
| mixed | meantop100 | +0.454 (1/1) | +0.275 (1/1) |
| fwd | maxy | +0.032 (1/1) | +0.030 (1/1) |
| fwd | expdecay | +0.027 (1/1) | +0.025 (1/1) |
| fwd | meantop100 | +0.049 (1/1) | +0.030 (1/1) |

## Pool all_pairs

| data | setting | maxy | expdecay (0.1, top 100) | mean top 100 |
|---|---|---|---|---|
| mixed | no_rc | 0.373 | 0.450 | 0.368 |
| mixed | rc_fwd_rows_only | 0.373 | 0.450 | 0.368 |
| mixed | rc_strand_aware | 0.752 | 0.879 | 0.865 |
| fwd | no_rc | 0.723 | 0.859 | 0.713 |
| fwd | rc_fwd_rows_only | 0.723 | 0.859 | 0.713 |
| fwd | rc_strand_aware | 0.752 | 0.879 | 0.865 |

Effect of the rc setting inside each data type, paired over data sets (AUPRC difference; n positive / n):

| data | scorer | rc_strand_aware - no_rc | rc_fwd_rows_only - no_rc |
|---|---|---|---|
| mixed | maxy | +0.379 (1/1) | +0.000 (0/1) |
| mixed | expdecay | +0.429 (1/1) | +0.000 (0/1) |
| mixed | meantop100 | +0.498 (1/1) | +0.000 (0/1) |
| fwd | maxy | +0.028 (1/1) | +0.000 (0/1) |
| fwd | expdecay | +0.020 (1/1) | +0.000 (0/1) |
| fwd | meantop100 | +0.153 (1/1) | +0.000 (0/1) |

Note: with rc_strand_aware the 'mixed' and 'fwd' numbers should be identical (the score does not depend on which strand a read was written in); a difference would mean a bug.

