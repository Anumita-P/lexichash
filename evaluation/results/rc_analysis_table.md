# Reverse-complement analysis: AUPRC by setting and scorer (pool pipeline_a5)

Mean +- standard deviation over mask seeds. 'better' = seeds in which the scorer beats max-y (paired by seed).

## P. falciparum (mixed strands, 8 seeds)

| setting | max-y | exp-decay (0.1, top 100) | change (better) | mean of top 100 | change (better) |
|---|---|---|---|---|---|
| no_rc | 0.069 +- 0.038 | 0.220 +- 0.056 | +0.151 (8/8) | 0.197 +- 0.049 | +0.128 (8/8) |
| rc_fwd_rows_only | 0.105 +- 0.055 | 0.238 +- 0.067 | +0.133 (8/8) | 0.237 +- 0.063 | +0.132 (8/8) |
| rc_strand_aware | 0.109 +- 0.053 | 0.351 +- 0.073 | +0.242 (8/8) | 0.353 +- 0.072 | +0.244 (8/8) |

## NCTC1080 (one strand, 5 seeds)

| setting | max-y | exp-decay (0.1, top 100) | change (better) | mean of top 100 | change (better) |
|---|---|---|---|---|---|
| no_rc | 0.825 +- 0.007 | 0.915 +- 0.005 | +0.090 (5/5) | 0.932 +- 0.004 | +0.106 (5/5) |
| rc_fwd_rows_only | 0.611 +- 0.008 | 0.671 +- 0.006 | +0.059 (5/5) | 0.679 +- 0.005 | +0.068 (5/5) |
| rc_strand_aware | 0.384 +- 0.007 | 0.467 +- 0.005 | +0.083 (5/5) | 0.491 +- 0.005 | +0.108 (5/5) |
