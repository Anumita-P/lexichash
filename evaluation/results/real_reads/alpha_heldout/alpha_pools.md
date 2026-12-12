# Real E. coli reads: pools of alpha 5, 10 and 20, and the held-out check (Aqua, 7 Dec 2026)

12 sets: HiFi and Nanopore, windows w1-w3 (original) and h_w1-h_w3 (held out: other windows, other reads; prepared before any result).
Reads as sequenced (mixed strands), strand-aware reverse complements, 500 masks, mask seeds 1-3 (mean per set, then over the 3 sets).
Recall = share of true pairs inside the pool. Held-out decision: `heldout_check.md` (rule fixed before the results).

## Pool recall

| read type | sets | alpha 5 | alpha 10 | alpha 20 |
|---|---|---|---|---|
| HiFi | original | 0.653 | 0.991 | 1.000 |
| HiFi | held-out | 0.639 | 0.999 | 1.000 |
| Nanopore | original | 0.585 | 0.952 | 0.999 |
| Nanopore | held-out | 0.590 | 0.964 | 0.999 |

## AUPRC by pool

| read type | sets | scorer | all pairs | alpha 5 | alpha 10 | alpha 20 |
|---|---|---|---|---|---|---|
| HiFi | original | exp-decay (0.02, all masks) | 0.992 | 0.656 | 0.984 | 0.992 |
| HiFi | original | exp-decay (0.1, top 100) | 0.790 | 0.591 | 0.793 | 0.791 |
| HiFi | original | mean of top 100 | 0.791 | 0.591 | 0.793 | 0.791 |
| HiFi | original | max y | 0.469 | 0.555 | 0.632 | 0.469 |
| HiFi | held-out | exp-decay (0.02, all masks) | 0.995 | 0.642 | 0.994 | 0.995 |
| HiFi | held-out | exp-decay (0.1, top 100) | 0.817 | 0.585 | 0.819 | 0.818 |
| HiFi | held-out | mean of top 100 | 0.818 | 0.585 | 0.819 | 0.818 |
| HiFi | held-out | max y | 0.558 | 0.555 | 0.673 | 0.558 |
| Nanopore | original | exp-decay (0.02, all masks) | 0.935 | 0.575 | 0.903 | 0.935 |
| Nanopore | original | exp-decay (0.1, top 100) | 0.912 | 0.566 | 0.881 | 0.912 |
| Nanopore | original | mean of top 100 | 0.941 | 0.577 | 0.910 | 0.942 |
| Nanopore | original | max y | 0.670 | 0.467 | 0.647 | 0.670 |
| Nanopore | held-out | exp-decay (0.02, all masks) | 0.939 | 0.579 | 0.914 | 0.939 |
| Nanopore | held-out | exp-decay (0.1, top 100) | 0.915 | 0.569 | 0.891 | 0.914 |
| Nanopore | held-out | mean of top 100 | 0.945 | 0.581 | 0.921 | 0.946 |
| Nanopore | held-out | max y | 0.684 | 0.476 | 0.663 | 0.684 |
