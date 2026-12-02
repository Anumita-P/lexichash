# Leave-one-data-set-out choice of the scorer parameters

41 NCTC data sets, no reverse complements, theta >= 0.2, AUPRC averaged over seeds per data set. The parameters are chosen on 40 data sets (best mean AUPRC) and applied to the 41st. Differences are against the original max-y score, paired by data set; interval = bootstrap over data sets (95 %).

## Pool pipeline_a5

| score | mean AUPRC | difference to max-y | 95 % interval | data sets better than max-y |
|---|---|---|---|---|
| max-y (original) | 0.776 | +0.000 | - | 0 of 41 |
| default decay 0.1, top 100 (no selection) | 0.899 | +0.123 | +0.106 to +0.142 | 41 of 41 |
| leave-one-out choice, expdecay only | 0.914 | +0.138 | +0.119 to +0.158 | 41 of 41 |
| best fixed on all 41, in-sample (expdecay decay=0.01,top_k=100) | 0.914 | +0.138 | +0.119 to +0.158 | 41 of 41 |
| leave-one-out choice, all families | 0.914 | +0.139 | +0.120 to +0.159 | 41 of 41 |
| best fixed on all 41, in-sample (meantop top_k=100) | 0.914 | +0.139 | +0.120 to +0.159 | 41 of 41 |
| best per data set (oracle) | 0.915 | +0.139 | +0.120 to +0.159 | 41 of 41 |

Candidates chosen in the 41 leave-one-out rounds (all families / expdecay only):

* all families: meantop top_k=100 x 41
* expdecay only: expdecay decay=0.01,top_k=100 x 41

Default minus leave-one-out choice (expdecay only): mean -0.0146 AUPRC, the default is better on 0 and worse on 41 data sets.

## Pool all_pairs

| score | mean AUPRC | difference to max-y | 95 % interval | data sets better than max-y |
|---|---|---|---|---|
| max-y (original) | 0.799 | +0.000 | - | 0 of 41 |
| default decay 0.1, top 100 (no selection) | 0.941 | +0.142 | +0.121 to +0.166 | 41 of 41 |
| leave-one-out choice, expdecay only | 0.954 | +0.155 | +0.132 to +0.181 | 41 of 41 |
| best fixed on all 41, in-sample (expdecay decay=0.01,top_k=50) | 0.954 | +0.155 | +0.132 to +0.181 | 41 of 41 |
| leave-one-out choice, all families | 0.954 | +0.155 | +0.132 to +0.181 | 41 of 41 |
| best per data set (oracle) | 0.954 | +0.156 | +0.133 to +0.182 | 41 of 41 |

Candidates chosen in the 41 leave-one-out rounds (all families / expdecay only):

* all families: expdecay decay=0.01,top_k=50 x 41
* expdecay only: expdecay decay=0.01,top_k=50 x 41

Default minus leave-one-out choice (expdecay only): mean -0.0128 AUPRC, the default is better on 1 and worse on 40 data sets.

