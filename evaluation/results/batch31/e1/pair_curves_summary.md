# E1: error type versus total error (pair level)

Random 2,000 bp sequences mutated at total error e with substitution share s (rest split evenly into insertions and deletions); 3 mask seeds; 500 masks; related pairs against 100,000 unrelated pairs. Plan and decision rules: `evaluation/PLAN_batch31.md`.

## Share of masks with y >= 14 (related pairs)

| e \ substitution share | 0% | 20% | 50% | 100% |
|---|---|---|---|---|
| 2% | 0.715 | 0.707 | 0.698 | 0.683 |
| 5% | 0.435 | 0.425 | 0.413 | 0.392 |
| 10% | 0.194 | 0.186 | 0.174 | 0.159 |
| 15% | 0.088 | 0.081 | 0.074 | 0.064 |
| 20% | 0.038 | 0.035 | 0.031 | 0.026 |

## Effective per-base error from the decay of P(y >= l), l = 10..24

If a prefix of length l needs l error-free bases, P(y >= l) decays like (1 - e_eff)^l; e_eff above e means the selection itself is also lost.

| e \ substitution share | 0% | 20% | 50% | 100% |
|---|---|---|---|---|
| 2% | 0.020 | 0.020 | 0.020 | 0.020 |
| 5% | 0.049 | 0.050 | 0.050 | 0.050 |
| 10% | 0.099 | 0.099 | 0.099 | 0.100 |
| 15% | 0.146 | 0.149 | 0.149 | 0.150 |
| 20% | 0.196 | 0.198 | 0.200 | 0.199 |

## True-positive rate at false-positive rate 0.001, scorer expdecay(0.1,top100)

| e \ substitution share | 0% | 20% | 50% | 100% |
|---|---|---|---|---|
| 2% | 1.000 | 1.000 | 1.000 | 1.000 |
| 5% | 1.000 | 1.000 | 1.000 | 1.000 |
| 10% | 1.000 | 1.000 | 1.000 | 1.000 |
| 15% | 1.000 | 1.000 | 1.000 | 1.000 |
| 20% | 1.000 | 1.000 | 1.000 | 1.000 |

## True-positive rate at false-positive rate 0.0001, scorer expdecay(0.1,top100)

| e \ substitution share | 0% | 20% | 50% | 100% |
|---|---|---|---|---|
| 2% | 1.000 | 1.000 | 1.000 | 1.000 |
| 5% | 1.000 | 1.000 | 1.000 | 1.000 |
| 10% | 1.000 | 1.000 | 1.000 | 1.000 |
| 15% | 1.000 | 1.000 | 1.000 | 1.000 |
| 20% | 1.000 | 1.000 | 1.000 | 1.000 |

## True-positive rate at false-positive rate 0.001, scorer maxy

| e \ substitution share | 0% | 20% | 50% | 100% |
|---|---|---|---|---|
| 2% | 1.000 | 1.000 | 1.000 | 1.000 |
| 5% | 1.000 | 1.000 | 1.000 | 1.000 |
| 10% | 1.000 | 1.000 | 1.000 | 1.000 |
| 15% | 1.000 | 1.000 | 1.000 | 1.000 |
| 20% | 1.000 | 1.000 | 0.999 | 0.997 |

## True-positive rate at false-positive rate 0.0001, scorer maxy

| e \ substitution share | 0% | 20% | 50% | 100% |
|---|---|---|---|---|
| 2% | 1.000 | 1.000 | 1.000 | 1.000 |
| 5% | 1.000 | 1.000 | 1.000 | 1.000 |
| 10% | 1.000 | 1.000 | 1.000 | 1.000 |
| 15% | 1.000 | 1.000 | 1.000 | 1.000 |
| 20% | 0.999 | 0.996 | 0.993 | 0.984 |

## H1 check: indel-only minus substitution-only (paired by mask seed)

| e | scorer | TPR@1e-4 indel-only | TPR@1e-4 sub-only | difference (mean over seeds) | difference range over seeds |
|---|---|---|---|---|---|
| 5% | expdecay(0.1,top100) | 1.000 | 1.000 | +0.000 | +0.000 to +0.000 |
| 5% | maxy | 1.000 | 1.000 | +0.000 | +0.000 to +0.000 |
| 10% | expdecay(0.1,top100) | 1.000 | 1.000 | +0.000 | +0.000 to +0.000 |
| 10% | maxy | 1.000 | 1.000 | +0.000 | +0.000 to +0.000 |
| 15% | expdecay(0.1,top100) | 1.000 | 1.000 | +0.000 | +0.000 to +0.000 |
| 15% | maxy | 1.000 | 1.000 | +0.000 | +0.000 to +0.000 |

Pre-registered gate (E1 part): indel-only lower by at least 0.05 at two of three rates -> randstrobe branch opens. Rates meeting it for the default scorer: **0 of 3**.

