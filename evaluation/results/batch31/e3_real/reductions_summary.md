# E3: homopolymer reductions

Gain = metric(reduced) minus metric(raw) on the same data set, same mask seeds; truth from original read lengths. Pools: `all_pairs` (every pair scored) and `pipeline_a*` (candidates from the C++ pipeline). Setting: single strand (no_rc).

## Gain in auprc, pool all_pairs

| group | reduction | scorer | mean gain | min | max | data sets |
|---|---|---|---|---|---|---|
| hifi | cap2 | expdecay_0.02_all | +0.0005 | +0.0004 | +0.0009 | 6 |
| hifi | cap2 | expdecay_0.1_top100 | -0.0040 | -0.0076 | -0.0020 | 6 |
| hifi | hpc | expdecay_0.02_all | +0.0029 | +0.0001 | +0.0094 | 6 |
| hifi | hpc | expdecay_0.1_top100 | -0.0010 | -0.0080 | +0.0219 | 6 |
| ont | cap2 | expdecay_0.02_all | +0.0037 | +0.0010 | +0.0067 | 6 |
| ont | cap2 | expdecay_0.1_top100 | +0.0051 | +0.0022 | +0.0093 | 6 |
| ont | hpc | expdecay_0.02_all | -0.0023 | -0.0100 | +0.0091 | 6 |
| ont | hpc | expdecay_0.1_top100 | +0.0010 | -0.0068 | +0.0139 | 6 |

## Gain in auprc, pool pipeline

| group | reduction | scorer | mean gain | min | max | data sets |
|---|---|---|---|---|---|---|
| hifi | cap2 | expdecay_0.02_all | -0.0015 | -0.0061 | +0.0035 | 6 |
| hifi | cap2 | expdecay_0.1_top100 | -0.0035 | -0.0089 | +0.0020 | 6 |
| hifi | hpc | expdecay_0.02_all | +0.0111 | -0.0068 | +0.0350 | 6 |
| hifi | hpc | expdecay_0.1_top100 | +0.0133 | -0.0105 | +0.0536 | 6 |
| ont | cap2 | expdecay_0.02_all | +0.0028 | -0.0022 | +0.0090 | 6 |
| ont | cap2 | expdecay_0.1_top100 | +0.0039 | -0.0015 | +0.0107 | 6 |
| ont | hpc | expdecay_0.02_all | +0.0076 | -0.0050 | +0.0261 | 6 |
| ont | hpc | expdecay_0.1_top100 | +0.0082 | -0.0047 | +0.0280 | 6 |

## Gain in p_at_r80, pool all_pairs

| group | reduction | scorer | mean gain | min | max | data sets |
|---|---|---|---|---|---|---|
| hifi | cap2 | expdecay_0.02_all | +0.0002 | -0.0001 | +0.0008 | 6 |
| hifi | cap2 | expdecay_0.1_top100 | -0.0047 | -0.0082 | -0.0025 | 6 |
| hifi | hpc | expdecay_0.02_all | +0.0061 | +0.0000 | +0.0217 | 6 |
| hifi | hpc | expdecay_0.1_top100 | -0.0018 | -0.0090 | +0.0212 | 6 |
| ont | cap2 | expdecay_0.02_all | +0.0035 | +0.0013 | +0.0060 | 6 |
| ont | cap2 | expdecay_0.1_top100 | +0.0051 | +0.0018 | +0.0104 | 6 |
| ont | hpc | expdecay_0.02_all | -0.0011 | -0.0117 | +0.0183 | 6 |
| ont | hpc | expdecay_0.1_top100 | -0.0007 | -0.0099 | +0.0159 | 6 |

## Gain in p_at_r80, pool pipeline

| group | reduction | scorer | mean gain | min | max | data sets |
|---|---|---|---|---|---|---|
| hifi | cap2 | expdecay_0.02_all | +0.0000 | +0.0000 | +0.0000 | 6 |
| hifi | cap2 | expdecay_0.1_top100 | +0.0000 | +0.0000 | +0.0000 | 6 |
| hifi | hpc | expdecay_0.02_all | +0.0000 | +0.0000 | +0.0000 | 6 |
| hifi | hpc | expdecay_0.1_top100 | +0.0000 | +0.0000 | +0.0000 | 6 |
| ont | cap2 | expdecay_0.02_all | +0.0000 | +0.0000 | +0.0000 | 6 |
| ont | cap2 | expdecay_0.1_top100 | +0.0000 | +0.0000 | +0.0000 | 6 |
| ont | hpc | expdecay_0.02_all | +0.0000 | +0.0000 | +0.0000 | 6 |
| ont | hpc | expdecay_0.1_top100 | +0.0000 | +0.0000 | +0.0000 | 6 |

## Absolute values, default scorer, pool all_pairs (mean over data sets and seeds)

| group | reduction | AUPRC | precision at 80% recall | recall scored |
|---|---|---|---|---|
| hifi | cap2 | 0.9692 | 0.9700 | 1.0000 |
| hifi | hpc | 0.9722 | 0.9728 | 1.0000 |
| hifi | raw | 0.9732 | 0.9747 | 1.0000 |
| ont | cap2 | 0.9283 | 0.8731 | 1.0000 |
| ont | hpc | 0.9242 | 0.8673 | 1.0000 |
| ont | raw | 0.9231 | 0.8680 | 1.0000 |
