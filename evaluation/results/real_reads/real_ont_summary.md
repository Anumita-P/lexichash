# Simulated-read reverse-complement test (PBSIM3, exact truth)

3 simulated data sets (genome x simulation seed): ecoli_ont_w1, ecoli_ont_w2, ecoli_ont_w3.

Reads per set 1019-1038 (mean 1029); true pairs (theta >= 0.2) 6699-7218; share of true pairs on opposite strands 49.6% (mean; the single-strand control copy has 0%).

Mean AUPRC over the data sets. 'mixed' = reads as sequenced (both strands); 'fwd' = the same reads turned to the reference strand.


## Pool pipeline_a5

| data | setting | maxy | expdecay (0.1, top 100) | mean top 100 |
|---|---|---|---|---|
| mixed | no_rc | 0.343 | 0.453 | 0.464 |
| mixed | rc_fwd_rows_only | 0.472 | 0.521 | 0.526 |
| mixed | rc_strand_aware | 0.467 | 0.566 | 0.577 |
| fwd | no_rc | 0.487 | 0.582 | 0.591 |
| fwd | rc_fwd_rows_only | 0.485 | 0.570 | 0.579 |
| fwd | rc_strand_aware | 0.467 | 0.566 | 0.577 |

Effect of the rc setting inside each data type, paired over data sets (AUPRC difference; n positive / n):

| data | scorer | rc_strand_aware - no_rc | rc_fwd_rows_only - no_rc |
|---|---|---|---|
| mixed | maxy | +0.124 (3/3) | +0.129 (3/3) |
| mixed | expdecay | +0.113 (3/3) | +0.068 (3/3) |
| mixed | meantop100 | +0.113 (3/3) | +0.062 (3/3) |
| fwd | maxy | -0.019 (0/3) | -0.002 (2/3) |
| fwd | expdecay | -0.016 (0/3) | -0.012 (0/3) |
| fwd | meantop100 | -0.014 (0/3) | -0.012 (0/3) |

## Pool all_pairs

| data | setting | maxy | expdecay (0.1, top 100) | mean top 100 |
|---|---|---|---|---|
| mixed | no_rc | 0.366 | 0.485 | 0.496 |
| mixed | rc_fwd_rows_only | 0.366 | 0.485 | 0.496 |
| mixed | rc_strand_aware | 0.670 | 0.912 | 0.941 |
| fwd | no_rc | 0.726 | 0.924 | 0.944 |
| fwd | rc_fwd_rows_only | 0.726 | 0.924 | 0.944 |
| fwd | rc_strand_aware | 0.670 | 0.912 | 0.941 |

Effect of the rc setting inside each data type, paired over data sets (AUPRC difference; n positive / n):

| data | scorer | rc_strand_aware - no_rc | rc_fwd_rows_only - no_rc |
|---|---|---|---|
| mixed | maxy | +0.304 (3/3) | +0.000 (0/3) |
| mixed | expdecay | +0.427 (3/3) | +0.000 (0/3) |
| mixed | meantop100 | +0.445 (3/3) | +0.000 (0/3) |
| fwd | maxy | -0.056 (0/3) | +0.000 (0/3) |
| fwd | expdecay | -0.012 (0/3) | +0.000 (0/3) |
| fwd | meantop100 | -0.002 (2/3) | +0.000 (0/3) |

Note: with rc_strand_aware the 'mixed' and 'fwd' numbers should be identical (the score does not depend on which strand a read was written in); a difference would mean a bug.

