# Batch 45: retrieval workload of exact score-aware candidate retrieval (measurement only, 12 Dec 2026)

No new data, no change to the method. For 41 NCTC sets (CLR, no reverse complements), 12 real E. coli sets (6 HiFi, 6
Nanopore, reverse complements, strand-aware) and the real P. falciparum set (2,000 reads, reverse complements): sketches of mask
seed 1 (500 masks, max_k 32, min_k 14), regenerated with the same binary and settings as the stored runs because the sketch
files were not kept (`/home/claude/b41/lh_sa`, byte-identical to the reference; the regenerated sketches reproduce the stored
seed-1 all-pairs AUPRC of max y, mean of top 100 and both decays to within 3.3e-16 on all 53 sets with stored results; P.
falciparum has no stored 500-mask run). Then `keyscore.c` (per strand-labelled pair: per-mask grade, six scores, level
aggregates) and `evaluation/retrieval_workload.py` (prefix-tree volumes, threshold-algorithm stop and certificate per score,
per-mask emission counts, composition of large groups); `evaluation/retrieval_workload_summary.py` writes the tables.

- `per_dataset/*.json`: everything per data set, all levels 32..14, both budgets (T = 5n and T = n).
- `per_dataset_long.csv`, `per_dataset.md` (one table per score, T = 5n), `by_kind.md` (by read type; model against
  observation; reproduction check).
- `keyscore.c`, `run_all.sh`: how the per-pair files were made (the per-pair binaries, 12-50 MB each, are not kept).

Costs are operation counts (pair emissions per mask), not timings.
