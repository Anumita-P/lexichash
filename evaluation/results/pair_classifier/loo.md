# Learned pair scorer, leave-one-data-set-out

41 NCTC data sets, no reverse complements, theta >= 0.2, 500 masks (one mask seed), pool = the alpha 5 candidates of the pipeline, evaluated over all read pairs (pairs outside the pool score 0). Each classifier is trained on the candidate pairs of the other data sets only. Secondary metrics: Spearman / Pearson of score against ground-truth theta on the true pairs that were scored, and the tie-aware overlap of the 1,000 best predicted pairs with the 1,000 best ground-truth pairs.

| scorer | AUPRC | AUROC | precision at n_true | Spearman | Pearson | top-1000 overlap |
|---|---|---|---|---|---|---|
| maxy | 0.776 | 0.968 | 0.786 | 0.173 | 0.148 | 0.328 |
| expdecay(0.1,100) | 0.900 | 0.969 | 0.872 | 0.357 | 0.305 | 0.463 |
| meantop100 | 0.916 | 0.969 | 0.887 | 0.488 | 0.416 | 0.528 |
| logreg(y) | 0.924 | 0.969 | 0.902 | 0.540 | 0.331 | 0.538 |
| logreg(y+len) | 0.924 | 0.969 | 0.903 | 0.564 | 0.333 | 0.553 |
| gbm(y) | 0.924 | 0.969 | 0.900 | 0.559 | 0.343 | 0.558 |
| gbm(y+len) | 0.924 | 0.969 | 0.902 | 0.565 | 0.341 | 0.556 |
| mlp(y+len) | 0.925 | 0.969 | 0.903 | 0.566 | 0.339 | 0.551 |

## Paired AUPRC difference over data sets (bootstrap 95 % interval)

| scorer | against | mean difference | 95 % interval | better on |
|---|---|---|---|---|
| logreg(y) | meantop100 | +0.008 | +0.007 to +0.009 | 40 of 41 |
| logreg(y) | maxy | +0.147 | +0.128 to +0.168 | 41 of 41 |
| logreg(y+len) | meantop100 | +0.009 | +0.007 to +0.010 | 41 of 41 |
| logreg(y+len) | maxy | +0.148 | +0.129 to +0.168 | 41 of 41 |
| gbm(y) | meantop100 | +0.008 | +0.007 to +0.009 | 41 of 41 |
| gbm(y) | maxy | +0.147 | +0.128 to +0.168 | 41 of 41 |
| gbm(y+len) | meantop100 | +0.009 | +0.007 to +0.010 | 41 of 41 |
| gbm(y+len) | maxy | +0.148 | +0.129 to +0.168 | 41 of 41 |
| mlp(y+len) | meantop100 | +0.009 | +0.008 to +0.011 | 41 of 41 |
| mlp(y+len) | maxy | +0.148 | +0.129 to +0.169 | 41 of 41 |
