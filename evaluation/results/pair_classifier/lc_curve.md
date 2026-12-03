# Learning curve of the learned pair scorer

Test: 12 fixed held-out data sets (NCTC2218, NCTC3168, NCTC3438, NCTC4169, NCTC4450, NCTC4671, NCTC4672, NCTC4673, NCTC4675, NCTC4725, NCTC5050, NCTC5051). Training: m data sets drawn at random from the other 29 (3 draws, mean and std over draws). No reverse complements, 500 masks, alpha 5 pool, AUPRC over all pairs.

| model | m training data sets | mean AUPRC | std over draws |
|---|---|---|---|
| gbm(y+len) | 2 | 0.9055 | 0.0008 |
| gbm(y+len) | 5 | 0.9070 | 0.0003 |
| gbm(y+len) | 10 | 0.9075 | 0.0002 |
| gbm(y+len) | 20 | 0.9081 | 0.0001 |
| gbm(y+len) | 29 | 0.9082 | 0.0000 |
| logreg(y+len) | 2 | 0.9071 | 0.0015 |
| logreg(y+len) | 5 | 0.9084 | 0.0001 |
| logreg(y+len) | 10 | 0.9082 | 0.0002 |
| logreg(y+len) | 20 | 0.9083 | 0.0001 |
| logreg(y+len) | 29 | 0.9083 | 0.0000 |
| maxy (no training) | 0 | 0.7409 |  |
| meantop100 (no training) | 0 | 0.8999 |  |
