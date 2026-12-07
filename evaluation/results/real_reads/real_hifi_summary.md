# Simulated-read reverse-complement test (PBSIM3, exact truth)

3 simulated data sets (genome x simulation seed): ecoli_hifi_w1, ecoli_hifi_w2, ecoli_hifi_w3.

Reads per set 988-1029 (mean 1004); true pairs (theta >= 0.2) 6346-6617; share of true pairs on opposite strands 49.6% (mean; the single-strand control copy has 0%).

Mean AUPRC over the data sets. 'mixed' = reads as sequenced (both strands); 'fwd' = the same reads turned to the reference strand.


## Pool pipeline_a5

| data | setting | maxy | expdecay (0.1, top 100) | mean top 100 |
|---|---|---|---|---|
| mixed | no_rc | 0.329 | 0.488 | 0.488 |
| mixed | rc_fwd_rows_only | 0.556 | 0.602 | 0.602 |
| mixed | rc_strand_aware | 0.555 | 0.591 | 0.591 |
| fwd | no_rc | 0.566 | 0.650 | 0.650 |
| fwd | rc_fwd_rows_only | 0.565 | 0.647 | 0.647 |
| fwd | rc_strand_aware | 0.555 | 0.591 | 0.591 |

Effect of the rc setting inside each data type, paired over data sets (AUPRC difference; n positive / n):

| data | scorer | rc_strand_aware - no_rc | rc_fwd_rows_only - no_rc |
|---|---|---|---|
| mixed | maxy | +0.226 (3/3) | +0.227 (3/3) |
| mixed | expdecay | +0.103 (3/3) | +0.114 (3/3) |
| mixed | meantop100 | +0.103 (3/3) | +0.114 (3/3) |
| fwd | maxy | -0.011 (1/3) | -0.001 (1/3) |
| fwd | expdecay | -0.059 (0/3) | -0.003 (1/3) |
| fwd | meantop100 | -0.059 (0/3) | -0.003 (1/3) |

## Pool all_pairs

| data | setting | maxy | expdecay (0.1, top 100) | mean top 100 |
|---|---|---|---|---|
| mixed | no_rc | 0.282 | 0.508 | 0.508 |
| mixed | rc_fwd_rows_only | 0.282 | 0.508 | 0.508 |
| mixed | rc_strand_aware | 0.469 | 0.790 | 0.791 |
| fwd | no_rc | 0.552 | 0.969 | 0.969 |
| fwd | rc_fwd_rows_only | 0.552 | 0.969 | 0.969 |
| fwd | rc_strand_aware | 0.469 | 0.790 | 0.791 |

Effect of the rc setting inside each data type, paired over data sets (AUPRC difference; n positive / n):

| data | scorer | rc_strand_aware - no_rc | rc_fwd_rows_only - no_rc |
|---|---|---|---|
| mixed | maxy | +0.187 (3/3) | +0.000 (0/3) |
| mixed | expdecay | +0.282 (3/3) | +0.000 (0/3) |
| mixed | meantop100 | +0.283 (3/3) | +0.000 (0/3) |
| fwd | maxy | -0.083 (0/3) | +0.000 (0/3) |
| fwd | expdecay | -0.179 (0/3) | +0.000 (0/3) |
| fwd | meantop100 | -0.179 (0/3) | +0.000 (0/3) |

Note: with rc_strand_aware the 'mixed' and 'fwd' numbers should be identical (the score does not depend on which strand a read was written in); a difference would mean a bug.

