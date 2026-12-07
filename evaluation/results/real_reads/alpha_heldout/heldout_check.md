# Held-out check: exp-decay 0.02 over all masks (candidate) against the default

Fixed before the held-out results: primary = candidate minus default (exp-decay 0.1, top 100), AUPRC, mixed strands, strand-aware, all pairs, per set.

| Read type | Pool | Sets | Candidate | Default | Mean top 100 | Candidate minus default (better on, range) | Candidate minus mean top 100 |
|---|---|---|---|---|---|---|---|
| ecoli_hifi_h | all_pairs | 3 | 0.995 | 0.817 | 0.818 | +0.178 (3 of 3, +0.173 to +0.184) | +0.177 |
| ecoli_hifi_h | pipeline_a5 | 3 | 0.642 | 0.585 | 0.585 | +0.057 (3 of 3, +0.055 to +0.060) | +0.057 |
| ecoli_hifi_h | pipeline_a10 | 3 | 0.994 | 0.819 | 0.819 | +0.175 (3 of 3, +0.172 to +0.180) | +0.175 |
| ecoli_hifi_h | pipeline_a20 | 3 | 0.995 | 0.818 | 0.818 | +0.177 (3 of 3, +0.172 to +0.184) | +0.177 |
| ecoli_ont_h | all_pairs | 3 | 0.939 | 0.915 | 0.945 | +0.024 (3 of 3, +0.022 to +0.027) | -0.006 |
| ecoli_ont_h | pipeline_a5 | 3 | 0.579 | 0.569 | 0.581 | +0.009 (3 of 3, +0.008 to +0.011) | -0.002 |
| ecoli_ont_h | pipeline_a10 | 3 | 0.914 | 0.891 | 0.921 | +0.023 (3 of 3, +0.021 to +0.026) | -0.007 |
| ecoli_ont_h | pipeline_a20 | 3 | 0.939 | 0.914 | 0.946 | +0.024 (3 of 3, +0.022 to +0.027) | -0.007 |
