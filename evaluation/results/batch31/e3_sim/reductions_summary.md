# E3: homopolymer reductions

Gain = metric(reduced) minus metric(raw) on the same data set, same mask seeds; truth from original read lengths. Pools: `all_pairs` (every pair scored) and `pipeline_a*` (candidates from the C++ pipeline). Setting: single strand (no_rc).

## Gain in auprc, pool all_pairs

| group | reduction | scorer | mean gain | min | max | data sets |
|---|---|---|---|---|---|---|
| sim_q0 | cap2 | expdecay_0.02_all | +0.0001 | -0.0002 | +0.0004 | 3 |
| sim_q0 | cap2 | expdecay_0.1_top100 | -0.0012 | -0.0037 | +0.0006 | 3 |
| sim_q0 | hpc | expdecay_0.02_all | -0.0106 | -0.0116 | -0.0096 | 3 |
| sim_q0 | hpc | expdecay_0.1_top100 | -0.0089 | -0.0131 | -0.0068 | 3 |
| sim_q50 | cap2 | expdecay_0.02_all | +0.0044 | +0.0034 | +0.0053 | 3 |
| sim_q50 | cap2 | expdecay_0.1_top100 | +0.0079 | +0.0060 | +0.0092 | 3 |
| sim_q50 | hpc | expdecay_0.02_all | +0.0020 | +0.0008 | +0.0041 | 3 |
| sim_q50 | hpc | expdecay_0.1_top100 | +0.0071 | +0.0053 | +0.0108 | 3 |
| sim_q80 | cap2 | expdecay_0.02_all | +0.0048 | +0.0043 | +0.0052 | 3 |
| sim_q80 | cap2 | expdecay_0.1_top100 | +0.0121 | +0.0115 | +0.0132 | 3 |
| sim_q80 | hpc | expdecay_0.02_all | +0.0059 | +0.0053 | +0.0068 | 3 |
| sim_q80 | hpc | expdecay_0.1_top100 | +0.0173 | +0.0164 | +0.0185 | 3 |

## Gain in auprc, pool pipeline

| group | reduction | scorer | mean gain | min | max | data sets |
|---|---|---|---|---|---|---|
| sim_q0 | cap2 | expdecay_0.02_all | -0.0028 | -0.0040 | -0.0012 | 3 |
| sim_q0 | cap2 | expdecay_0.1_top100 | -0.0035 | -0.0037 | -0.0034 | 3 |
| sim_q0 | hpc | expdecay_0.02_all | -0.0032 | -0.0070 | +0.0012 | 3 |
| sim_q0 | hpc | expdecay_0.1_top100 | -0.0056 | -0.0089 | -0.0011 | 3 |
| sim_q50 | cap2 | expdecay_0.02_all | +0.0068 | +0.0022 | +0.0091 | 3 |
| sim_q50 | cap2 | expdecay_0.1_top100 | +0.0093 | +0.0043 | +0.0121 | 3 |
| sim_q50 | hpc | expdecay_0.02_all | +0.0033 | -0.0019 | +0.0109 | 3 |
| sim_q50 | hpc | expdecay_0.1_top100 | +0.0065 | +0.0013 | +0.0153 | 3 |
| sim_q80 | cap2 | expdecay_0.02_all | +0.0071 | +0.0052 | +0.0105 | 3 |
| sim_q80 | cap2 | expdecay_0.1_top100 | +0.0120 | +0.0100 | +0.0146 | 3 |
| sim_q80 | hpc | expdecay_0.02_all | +0.0067 | +0.0032 | +0.0133 | 3 |
| sim_q80 | hpc | expdecay_0.1_top100 | +0.0138 | +0.0099 | +0.0200 | 3 |

## Gain in p_at_r80, pool all_pairs

| group | reduction | scorer | mean gain | min | max | data sets |
|---|---|---|---|---|---|---|
| sim_q0 | cap2 | expdecay_0.02_all | +0.0001 | -0.0016 | +0.0024 | 3 |
| sim_q0 | cap2 | expdecay_0.1_top100 | +0.0002 | -0.0059 | +0.0051 | 3 |
| sim_q0 | hpc | expdecay_0.02_all | -0.0107 | -0.0116 | -0.0097 | 3 |
| sim_q0 | hpc | expdecay_0.1_top100 | -0.0094 | -0.0140 | -0.0055 | 3 |
| sim_q50 | cap2 | expdecay_0.02_all | +0.0082 | +0.0070 | +0.0103 | 3 |
| sim_q50 | cap2 | expdecay_0.1_top100 | +0.0151 | +0.0121 | +0.0172 | 3 |
| sim_q50 | hpc | expdecay_0.02_all | +0.0048 | +0.0023 | +0.0093 | 3 |
| sim_q50 | hpc | expdecay_0.1_top100 | +0.0118 | +0.0092 | +0.0160 | 3 |
| sim_q80 | cap2 | expdecay_0.02_all | +0.0102 | +0.0078 | +0.0114 | 3 |
| sim_q80 | cap2 | expdecay_0.1_top100 | +0.0223 | +0.0200 | +0.0250 | 3 |
| sim_q80 | hpc | expdecay_0.02_all | +0.0125 | +0.0104 | +0.0137 | 3 |
| sim_q80 | hpc | expdecay_0.1_top100 | +0.0327 | +0.0271 | +0.0390 | 3 |

## Gain in p_at_r80, pool pipeline

| group | reduction | scorer | mean gain | min | max | data sets |
|---|---|---|---|---|---|---|
| sim_q0 | cap2 | expdecay_0.02_all | +0.0019 | +0.0000 | +0.0052 | 3 |
| sim_q0 | cap2 | expdecay_0.1_top100 | +0.0018 | +0.0000 | +0.0031 | 3 |
| sim_q0 | hpc | expdecay_0.02_all | -0.0053 | -0.0113 | +0.0000 | 3 |
| sim_q0 | hpc | expdecay_0.1_top100 | -0.0046 | -0.0123 | +0.0000 | 3 |
| sim_q50 | cap2 | expdecay_0.02_all | +0.0140 | +0.0000 | +0.0330 | 3 |
| sim_q50 | cap2 | expdecay_0.1_top100 | +0.0095 | +0.0000 | +0.0208 | 3 |
| sim_q50 | hpc | expdecay_0.02_all | +0.0094 | -0.0012 | +0.0294 | 3 |
| sim_q50 | hpc | expdecay_0.1_top100 | +0.0131 | +0.0000 | +0.0301 | 3 |
| sim_q80 | cap2 | expdecay_0.02_all | +0.0138 | +0.0000 | +0.0246 | 3 |
| sim_q80 | cap2 | expdecay_0.1_top100 | +0.0113 | +0.0000 | +0.0179 | 3 |
| sim_q80 | hpc | expdecay_0.02_all | +0.0094 | +0.0000 | +0.0181 | 3 |
| sim_q80 | hpc | expdecay_0.1_top100 | +0.0132 | +0.0000 | +0.0207 | 3 |

## Absolute values, default scorer, pool all_pairs (mean over data sets and seeds)

| group | reduction | AUPRC | precision at 80% recall | recall scored |
|---|---|---|---|---|
| sim_q0 | cap2 | 0.9511 | 0.9209 | 1.0000 |
| sim_q0 | hpc | 0.9434 | 0.9112 | 1.0000 |
| sim_q0 | raw | 0.9523 | 0.9206 | 1.0000 |
| sim_q50 | cap2 | 0.9681 | 0.9473 | 1.0000 |
| sim_q50 | hpc | 0.9673 | 0.9440 | 1.0000 |
| sim_q50 | raw | 0.9602 | 0.9322 | 1.0000 |
| sim_q80 | cap2 | 0.9772 | 0.9642 | 1.0000 |
| sim_q80 | hpc | 0.9825 | 0.9746 | 1.0000 |
| sim_q80 | raw | 0.9651 | 0.9419 | 1.0000 |
