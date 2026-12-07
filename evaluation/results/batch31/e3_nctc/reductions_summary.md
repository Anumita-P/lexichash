# E3: homopolymer reductions

Gain = metric(reduced) minus metric(raw) on the same data set, same mask seeds; truth from original read lengths. Pools: `all_pairs` (every pair scored) and `pipeline_a*` (candidates from the C++ pipeline). Setting: single strand (no_rc).

## Gain in auprc, pool all_pairs

| group | reduction | scorer | mean gain | min | max | data sets |
|---|---|---|---|---|---|---|
| nctc | cap2 | expdecay_0.02_all | +0.0079 | -0.0067 | +0.0286 | 10 |
| nctc | cap2 | expdecay_0.1_top100 | +0.0047 | -0.0138 | +0.0178 | 10 |
| nctc | hpc | expdecay_0.02_all | +0.0144 | +0.0000 | +0.0514 | 10 |
| nctc | hpc | expdecay_0.1_top100 | +0.0110 | -0.0017 | +0.0311 | 10 |

## Gain in auprc, pool pipeline

| group | reduction | scorer | mean gain | min | max | data sets |
|---|---|---|---|---|---|---|
| nctc | cap2 | expdecay_0.02_all | +0.0121 | -0.0208 | +0.0327 | 10 |
| nctc | cap2 | expdecay_0.1_top100 | +0.0124 | -0.0234 | +0.0350 | 10 |
| nctc | hpc | expdecay_0.02_all | +0.0233 | -0.0216 | +0.0677 | 10 |
| nctc | hpc | expdecay_0.1_top100 | +0.0263 | -0.0173 | +0.0698 | 10 |

## Gain in p_at_r80, pool all_pairs

| group | reduction | scorer | mean gain | min | max | data sets |
|---|---|---|---|---|---|---|
| nctc | cap2 | expdecay_0.02_all | +0.0020 | -0.0148 | +0.0187 | 10 |
| nctc | cap2 | expdecay_0.1_top100 | +0.0029 | -0.0143 | +0.0217 | 10 |
| nctc | hpc | expdecay_0.02_all | +0.0055 | -0.0062 | +0.0434 | 10 |
| nctc | hpc | expdecay_0.1_top100 | +0.0148 | -0.0050 | +0.0746 | 10 |

## Gain in p_at_r80, pool pipeline

| group | reduction | scorer | mean gain | min | max | data sets |
|---|---|---|---|---|---|---|
| nctc | cap2 | expdecay_0.02_all | +0.0152 | -0.0152 | +0.1280 | 10 |
| nctc | cap2 | expdecay_0.1_top100 | +0.0119 | -0.0146 | +0.0977 | 10 |
| nctc | hpc | expdecay_0.02_all | +0.0240 | -0.0056 | +0.1704 | 10 |
| nctc | hpc | expdecay_0.1_top100 | +0.0277 | -0.0050 | +0.1473 | 10 |

## Absolute values, default scorer, pool all_pairs (mean over data sets and seeds)

| group | reduction | AUPRC | precision at 80% recall | recall scored |
|---|---|---|---|---|
| nctc | cap2 | 0.9465 | 0.9195 | 1.0000 |
| nctc | hpc | 0.9529 | 0.9313 | 1.0000 |
| nctc | raw | 0.9419 | 0.9166 | 1.0000 |
