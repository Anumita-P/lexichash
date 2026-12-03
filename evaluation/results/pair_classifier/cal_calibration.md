# Calibration of the learned pair scorer across data sets

Logistic regression on match lengths and read lengths, trained on the other 40 data sets (alpha 5 pools), 41 data sets. Smaller pools are the 2n and 1n candidates with the longest maximum match.

| pool | share of true pairs in the pool (mean, min-max) | mean predicted p (mean, min-max) | mean abs. gap | ECE (mean) | Brier (mean) | pairs kept at p >= 0.5 (mean, min-max) | precision at p >= 0.5 (mean, min-max) | recall at p >= 0.5 (mean, min-max) | recall of the whole pool (mean, min-max) |
|---|---|---|---|---|---|---|---|---|---|
| alpha 5 | 0.609 (0.422-0.783) | 0.609 (0.356-0.793) | 0.023 | 0.029 | 0.056 | 3037 (1730-4035) | 0.942 (0.886-0.978) | 0.872 (0.688-0.945) | 0.938 (0.708-0.986) |
| alpha 2 | 0.840 (0.593-0.935) | 0.831 (0.600-0.924) | 0.021 | 0.027 | 0.042 | 1689 (1197-1882) | 0.965 (0.919-0.987) | 0.507 (0.369-0.650) | 0.526 (0.374-0.687) |
| alpha 1 | 0.864 (0.585-0.952) | 0.856 (0.595-0.941) | 0.018 | 0.026 | 0.036 | 870 (591-963) | 0.970 (0.924-0.992) | 0.264 (0.183-0.335) | 0.271 (0.185-0.370) |

Reliability, alpha 5 pools of all held-out data sets pooled:

| predicted p (bin) | pairs | mean predicted | observed share true |
|---|---|---|---|
| 0.0-0.1 | 56771 | 0.032 | 0.021 |
| 0.1-0.2 | 10249 | 0.143 | 0.152 |
| 0.2-0.3 | 5675 | 0.247 | 0.289 |
| 0.3-0.4 | 4431 | 0.350 | 0.399 |
| 0.4-0.5 | 4061 | 0.449 | 0.505 |
| 0.5-0.6 | 4103 | 0.550 | 0.609 |
| 0.6-0.7 | 4512 | 0.651 | 0.674 |
| 0.7-0.8 | 5702 | 0.753 | 0.755 |
| 0.8-0.9 | 9076 | 0.855 | 0.848 |
| 0.9-1.0 | 101135 | 0.987 | 0.984 |
