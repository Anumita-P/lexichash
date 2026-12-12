# E1: error type versus total error (pair level)

Random 2,000 bp sequences mutated at total error e with substitution share s (rest split evenly into insertions and deletions); 3 mask seeds; 500 masks; related pairs against 100,000 unrelated pairs. Plan and decision rules: `evaluation/PLAN_batch31.md`.

## Share of masks with y >= 14 (related pairs)

| e \ substitution share | 0% | 100% |
|---|---|---|
| 15% | 0.094 | 0.069 |
| 20% | 0.041 | 0.027 |
| 25% | 0.019 | 0.011 |
| 30% | 0.008 | 0.004 |

## Effective per-base error from the decay of P(y >= l), l = 10..24

If a prefix of length l needs l error-free bases, P(y >= l) decays like (1 - e_eff)^l; e_eff above e means the selection itself is also lost.

| e \ substitution share | 0% | 100% |
|---|---|---|
| 15% | 0.144 | 0.148 |
| 20% | 0.195 | 0.194 |
| 25% | 0.237 | 0.241 |
| 30% | 0.276 | 0.295 |

## True-positive rate at false-positive rate 0.001, scorer expdecay(0.1,top100)

| e \ substitution share | 0% | 100% |
|---|---|---|
| 15% | 1.000 | 1.000 |
| 20% | 1.000 | 0.998 |
| 25% | 0.998 | 0.958 |
| 30% | 0.961 | 0.725 |

## True-positive rate at false-positive rate 0.0001, scorer expdecay(0.1,top100)

| e \ substitution share | 0% | 100% |
|---|---|---|
| 15% | 1.000 | 1.000 |
| 20% | 1.000 | 0.991 |
| 25% | 0.980 | 0.851 |
| 30% | 0.845 | 0.516 |

## True-positive rate at false-positive rate 0.001, scorer maxy

| e \ substitution share | 0% | 100% |
|---|---|---|
| 15% | 1.000 | 1.000 |
| 20% | 0.998 | 0.981 |
| 25% | 0.955 | 0.854 |
| 30% | 0.813 | 0.563 |

## True-positive rate at false-positive rate 0.0001, scorer maxy

| e \ substitution share | 0% | 100% |
|---|---|---|
| 15% | 0.999 | 0.996 |
| 20% | 0.970 | 0.908 |
| 25% | 0.826 | 0.649 |
| 30% | 0.572 | 0.331 |

## H1 check: indel-only minus substitution-only (paired by mask seed)

| e | scorer | TPR@1e-4 indel-only | TPR@1e-4 sub-only | difference (mean over seeds) | difference range over seeds |
|---|---|---|---|---|---|
| 15% | expdecay(0.1,top100) | 1.000 | 1.000 | +0.000 | +0.000 to +0.000 |
| 15% | maxy | 0.999 | 0.996 | +0.003 | +0.002 to +0.005 |

Pre-registered gate (E1 part): indel-only lower by at least 0.05 at two of three rates -> randstrobe branch opens. Rates meeting it for the default scorer: **0 of 3**.

