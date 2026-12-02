# Extra scorer runs on the IIT Madras Aqua cluster (2 Dec 2026)

Three runs of `evaluation/scorer_ablation.py` (the same script and metrics as `evaluation/results/scorer_ablation_Pfalciparum.md` and
`scorer_ablation_NCTC1080.md`), with more seeds than the laptop runs. True overlap theta >= 0.2. Each run has a raw file (one row per
seed, pool, setting, scorer, parameter) and `_summary.csv` (mean and standard deviation over seeds).

| Files | Data set | Masks | Seeds | Pools | Settings |
|---|---|---|---|---|---|
| `scorer_ablation_Pfalciparum_8seeds*.csv` | P. falciparum, 2,000 reads (mixed strands) | 200 | 1-8 | pipeline alpha 2, 5, 10 | no_rc, rc_fwd_rows_only, rc_strand_aware |
| `scorer_ablation_Pfalciparum_500masks*.csv` | P. falciparum | 500 | 1-3 | pipeline alpha 2, 5, 10 | same three |
| `scorer_ablation_NCTC1080_rc5*.csv` | NCTC1080, 1,003 reads (single strand) | 500 | 1-5 | all pairs, pipeline alpha 5 | same three |

The earlier laptop runs had 2 seeds (P. falciparum) and 1 seed with reverse complements (NCTC1080). The number of masks of the 500-mask run
is taken from the job name (`pf_500masks`); the other two use the values in the commands of `hpc/README.md`, section C.

## Mean AUPRC, pipeline pool alpha 5 (max-y = original LexicHash; exp-decay = decay 0.1, top 100; top-100 = mean of the 100 longest matches)

| Run | Setting | max-y | exp-decay | change (seeds better) | mean top 100 | change (seeds better) |
|---|---|---|---|---|---|---|
| P. falciparum, 200 masks | no_rc | 0.069 | 0.220 | +0.151 (8/8) | 0.197 | +0.128 (8/8) |
| | rc_fwd_rows_only | 0.105 | 0.238 | +0.133 (8/8) | 0.237 | +0.132 (8/8) |
| | rc_strand_aware | 0.109 | 0.351 | +0.242 (8/8) | 0.353 | +0.244 (8/8) |
| P. falciparum, 500 masks | no_rc | 0.079 | 0.266 | +0.187 (3/3) | 0.265 | +0.186 (3/3) |
| | rc_fwd_rows_only | 0.114 | 0.282 | +0.168 (3/3) | 0.295 | +0.181 (3/3) |
| | rc_strand_aware | 0.116 | 0.374 | +0.258 (3/3) | 0.390 | +0.275 (3/3) |
| NCTC1080, 500 masks | no_rc | 0.825 | 0.915 | +0.090 (5/5) | 0.932 | +0.106 (5/5) |
| | rc_fwd_rows_only | 0.611 | 0.671 | +0.059 (5/5) | 0.679 | +0.068 (5/5) |
| | rc_strand_aware | 0.384 | 0.467 | +0.083 (5/5) | 0.491 | +0.108 (5/5) |

NCTC1080 all pairs, no_rc: 0.846, 0.948 (+0.102, 5/5), 0.950 (+0.105, 5/5). The pools alpha 2 and 10 of P. falciparum show the same
direction (exp-decay better than max-y in 8/8 and 3/3 seeds in every setting; see the summary files). AUROC changes by at most 0.002 in
all rows, because the scorers only change the order of pairs with equal best match length.

## What the runs show
- The gain of the new scorers over max-y holds on a second data set (P. falciparum, a different organism and a mixed-strand data set),
  with more seeds than before, in all three reverse-complement settings.
- On P. falciparum reverse complements help a lot: the best setting is `rc_strand_aware`; max-y AUPRC 0.069 -> 0.109 and exp-decay
  0.220 -> 0.351 (alpha 5, 200 masks); AUROC 0.650 -> 0.712. Taking y from the forward rows only (`rc_fwd_rows_only`, what
  `refine_match_pairs()` did before the batch 3 strand fix; it now scores like `rc_strand_aware`) gives only part of this: 0.238 with
  exp-decay. So the strand fix of batch 3 is what the table shows as the step from 0.238 to 0.351.
- On NCTC1080 (about 0.3 % of the true pairs on opposite strands, see `../strand_composition.csv`) turning reverse complements on lowers all numbers (exp-decay pipeline AUPRC
  0.915 -> 0.671 -> 0.467; all pairs 0.948 -> 0.948 -> 0.642): the extra sketches only add chance matches. This is the expected direction
  for a one-strand data set, but it means the reverse-complement setting must be chosen to suit the data.
- Best parameters of the grid are at the small decay (0.01) and top 25-100 in most rows; the setting decay 0.1, top 100 used in the code is
  within 0.004-0.034 AUPRC of the best exp-decay grid point (usually under 0.02) (see the `*_summary.csv` files). Selecting the best grid point on the same data is optimistic, so
  the table above uses the fixed setting.
