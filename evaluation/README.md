# Evaluation

Shared evaluation code and the scorer ablation (resolve-list items 3 and 4).

| File | What it is |
|---|---|
| `lh_eval.py` | The one place that defines the ground truth and the metrics. `THETA = 0.2`: a pair is a true overlap when `a / (l1 + l2 - a) >= 0.2` (alignment length `a`, read lengths `l1`, `l2`), as in the LexicHash paper. ROC-AUC and PR-AUC are computed over **all** read pairs; pairs a method did not return count as score 0. |
| `scorer_ablation.py` | Compares ways of turning the per-mask match lengths of a read pair into one score. |
| `summarize_ablation.py` | Turns the raw CSV into a Markdown report. |
| `results/` | `scorer_ablation_<dataset>.csv` (raw, one row per seed, pool, setting and scorer) and `scorer_ablation_<dataset>.md` (the report). |

`tests/test_threshold_consistency.py` checks that every evaluation script uses `THETA` and that no
script passes a different threshold.

## Running the ablation

```bash
g++ -std=c++17 -fopenmp mycode/lexic_hash.cpp -o lexichash -O3 -march=native -lz
python3 evaluation/scorer_ablation.py --cpp-bin ./lexichash \
    --fasta LexicHash-main/data/NCTC1080/NCTC1080_reads.fasta.gz \
    --gt LexicHash-main/data/NCTC1080/NCTC1080_daligner_ground_truth.txt \
    --seeds 1 2 3 4 5 --rc-seeds 1 --out evaluation/results/scorer_ablation_NCTC1080
python3 evaluation/summarize_ablation.py --csv evaluation/results/scorer_ablation_NCTC1080.csv \
    --title "NCTC1080" --out evaluation/results/scorer_ablation_NCTC1080.md
```

The reverse-complement settings are about 6 times slower on NCTC1080, so `--rc-seeds` limits them to
some seeds. One seed of the NCTC1080 run takes about 2 minutes without reverse complements.

## What is compared

For a pair of reads, each mask `m` gives a shared-prefix length `y_m` of the two min-hash k-mers.

| Scorer | Definition |
|---|---|
| `maxy` | `max_m y_m` (original LexicHash) |
| `expdecay` | sort `y` descending, `sum_i y_(i) * (1 - decay)^i` over the `top_k` largest (our score) |
| `meantop` | mean of the `top_k` largest `y` |
| `count_ge` | number of masks with `y_m >= t` |
| `lik` | `sum_m 4^max(y_m - 14, 0)` |

**Pools.** `all_pairs` scores every pair (an upper bound for a scorer). `pipeline_aN` scores only the
`N * n_reads` pairs the prefix-tree step returns, which is how the scorer is used in the real pipeline.

**Reverse-complement settings.** `no_rc`: run without reverse complements. `rc_strand_aware`: reverse
complements on and the sketch rows chosen to match the strand of the pair. `rc_fwd_rows_only`: reverse
complements on, but `y` taken from the forward rows only, which is what `refine_match_pairs()` in
`experiment with lexichash/` did before the batch 3 strand fix (it now scores like `rc_strand_aware`).

## Things to keep in mind

* "Best of grid" is picked by AUPRC on the same data, so it is optimistic.
* ROC/PRC use the unordered pair and ignore the strand.
* The scorer only reorders the pairs the prefix-tree step returned. How many true pairs that step
  returns (`alpha`) limits what any scorer can reach; the report lists the share of true pairs inside
  each pool.
* Match lengths are read from the sketches produced by the C++ program, which is identical to the Python
  code on the same masks (`tests/equivalence_py_vs_cpp.py`). The vectorised `y` and exp-decay scores were
  checked against `yscore()` and `expdecayscore()` in the Python code (0 mismatches in 6,000 values).

## Mask strategies and multi-scale (batch 4)

```bash
# 9 mask strategies, one run of the C++ binary per strategy and seed (about 45 s each at 500 masks)
python3 evaluation/mask_ablation.py --cpp-bin build/lexichash --fasta NCTC1080_reads.fasta.gz \
    --gt NCTC1080_daligner_ground_truth.txt --n-hash 500 --seeds 1 2 3 4 5 --out evaluation/results/mask_ablation_NCTC1080_h500
python3 evaluation/summarize_batch4.py masks evaluation/results/mask_ablation_NCTC1080_h500.csv > evaluation/results/mask_ablation_NCTC1080_h500.md

# the four-stage multi-scale pipeline of LexicHash_1/run_module.py, with controls (about 7 min per seed on 2 cores)
python3 evaluation/multiscale_eval.py --fasta NCTC1080_reads.fasta.gz --gt NCTC1080_daligner_ground_truth.txt \
    --seeds 1 2 3 --out evaluation/results/multiscale_NCTC1080
```

Add `--rc` to `mask_ablation.py` for data with both strands (about 6x slower). The runs use CPU only (the C++ code uses OpenMP threads,
the scoring uses numpy); more cores make them faster, a GPU does not.

## Reverse-complement analysis (batch 12)

* `strand_composition.py` estimates the strand of every true pair from the reads (k-mers shared with the read and with its reverse
  complement; k = 20, a call needs at least twice as many shared k-mers on one strand and at least 10). Needed because the 41 NCTC ground truths
  have no strand column (`prepare_nctc.py` writes '+' everywhere). Check on P. falciparum, whose ground truth has real labels: the
  calls that are made agree with the labels for 99.4 % of the pairs, about 40 % of the pairs stay undecided (AT-rich, low-complexity reads share
  k-mers with their own reverse complement); the estimate of the opposite-strand share is 47.5 % against 48.2 % in the labels.
  Result in `results/strand_composition.csv`: all 41 NCTC data sets have at most 1.5 % opposite-strand pairs (pooled 0.3 % of the decided
  pairs, 3.9 % undecided); P. falciparum 47.5 %. So the reverse-complement settings can be judged on one data set only (P. falciparum).
  *[Scope: Addendum, 15 Dec 2026 (end of file) — this is the share among the truth file's pairs, not among the reads' overlaps.]*
* `plot_rc_analysis.py` draws `results/rc_analysis.{png,svg}` (AUPRC of max-y, exp-decay and mean of top 100 in the three settings for a
  mixed-strand and a single-strand data set, plus the opposite-strand share of every data set) and writes `results/rc_analysis_table.md`
  (same numbers with the paired change and the number of seeds in which the new scorer wins). The command is in the docstring.

## MinHash baseline (batch 13)

* `minhash_baseline.py` runs MinHash with the pairing and scoring code of the original repository (`LexicHash-main/LexicHash/MinHash.py`,
  `pairwise_comparison`) and a vectorised sketching step (the original needs hours per data set: 500 Python-level hash functions over
  every k-mer). Hash: `(a * code + b) mod p` on the 2-bit k-mer code, p and the coefficient range as in the original; checked by
  `tests/test_minhash_sketch.py` (equals the definition, share of equal entries estimates the k-mer Jaccard similarity, reverse
  complements, original pairing returns the overlapping pair only). Pools: `all_returned` (what MinHash returns) and `top_5n` (its 5n best
  pairs, the size of the LexicHash `pipeline_a5` pool). Same ground truth and metrics as every other run.
* `minhash_summary.py` joins those files with `results/nctc41_aqua/multi_dataset_long.csv` and writes the comparison tables (mean over data
  sets, paired differences with bootstrap intervals, best k per data set).
* On the cluster: `bash hpc/submit_nctc.sh --evals minhash` (one job per data set, k = 10 12 14 16 20, seeds 1-3), then
  `python3 evaluation/minhash_summary.py --minhash-dir ~/lh_results/minhash_nctc --long-csv evaluation/results/nctc41_aqua/multi_dataset_long.csv --out ~/lh_results/minhash_vs_lexichash`.
* Preliminary (NCTC1080, seed 1, 500 hash functions, pool top_5n): MinHash AUPRC 0.768 (k=10), 0.938 (k=12), 0.936 (k=14), 0.908 (k=16),
  0.773 (k=20), against LexicHash 0.825 (max-y), 0.916 (exp-decay), 0.932 (mean of top 100). A well-chosen k gives MinHash the same accuracy
  as the new LexicHash scorers on this data set; a badly chosen k loses 0.15-0.17. The 41-data-set run decides whether this holds generally.

## Leave-one-data-set-out parameter choice (batch 14)

`loo_parameter_selection.py` chooses the scorer parameters (decay x top-k grid, and the other score families) on 40 NCTC data sets and
scores them on the 41st, for every data set, from the raw files of the 41-data-set run. Output: `results/nctc41_aqua/loo_parameter_selection.{md,csv}`.
Result (pool pipeline_a5, mean AUPRC): max-y 0.776, code default (decay 0.1, top 100) 0.899, leave-one-out choice 0.914 (+0.138 over max-y,
95 % interval +0.119 to +0.158, better on 41 of 41); the same candidate (decay 0.01, top 100; mean of the top 100 when all families are
allowed) is chosen in all 41 rounds, so the choice does not depend on the data set it is scored on. All pairs: 0.799, 0.941, 0.954.

## Simulated reverse-complement test (batch 15)
* `simulate_reads.py` simulates reads with PBSIM3 from a reference genome (PBSIM places reads on both strands) and writes the reads, a 0-based
  `i j a strand` ground truth computed from the true positions (theta = o / (l1 + l2 - o) >= 0.2 as everywhere else; `a` is scaled by the read/reference
  length ratio so that `lh_eval.load_true_pairs` gives the same pairs), and a single-strand control: the same reads, each minus-strand read
  reverse-complemented back. Mixed against control isolates the effect of strand mixing. Checks: the strand labels agree 100 % with the independent
  k-mer estimate of `strand_composition.py`; `tests/test_simulate_reads.py` (arithmetic, and a real PBSIM run when `PBSIM` and `PBSIM_DATA` are set).
* `summarize_sim_rc.py` tabulates the cluster runs (`hpc/submit_simulate.sh`): mean AUPRC per pool, data type, rc setting and scorer, and the paired
  effect of the rc settings.
* `results/sim_rc_selftest/`: one run on a random 1.5 Mb genome, only to show that the pipeline works (not a result: random sequence has no repeats).

## Learned pair scorer and secondary metrics (batch 20)
`pair_classifier.py` asks whether a model trained on the match lengths of a read pair beats the best fixed score (mean of the top 100 match lengths).
`features` runs the C++ program on every data set (500 masks, alpha 5, no reverse complements, mask seed 1) and writes one row per candidate pair
(`*.csv.gz`, about 7 MB for the 41 data sets, not kept in the repository); `loo` trains on 40 data sets and scores the 41st, for logistic regression,
gradient boosting and a small neural network (MLP), each with and without the read lengths, and writes the table `loo.md` and `loo_long.csv`
(`results/pair_classifier/`). `lh_eval.py` now has `load_theta`, `theta_array` and `secondary_metrics` (Spearman and Pearson of score against
ground-truth theta on the true pairs that were scored, and a tie-aware top-k overlap); `tests/test_secondary_metrics.py` checks them.
Each run takes about 25 minutes (features) plus 25 minutes (leave-one-out) on two cores.

## Real HiFi and Nanopore reads (batch 21)
`prepare_long_reads.py` turns real reads of a genome that has a reference (PacBio HiFi BAM/FASTQ, Nanopore FASTA/FASTQ) into evaluation sets in the layout of
the NCTC ones: `NAME_reads.fasta` and a 0-based `NAME.txt` truth (`i j a strand`), so `pair_classifier.py features` and `lh_eval.py` read them unchanged.
Reads are mapped with minimap2 (`mappy`); a read is kept only if it maps uniquely (MAPQ >= 20, one hit covering >= 80 % of the read, no second hit covering
>= 20 %). Windows of the largest contig are cut out (`--n-windows`, `--n-reads`) and thinned to `--depth` coverage, so each window has about 1000 reads that
overlap each other like the NCTC sets. Truth = reference intervals overlapping with theta >= 0.2 (same logic as `simulate_reads.py`); the `_fwd` files are the
single-strand control. `tests/test_prepare_long_reads.py` simulates noisy reads with known positions and checks the truth (Jaccard 0.998 against the
position-based truth) and BAM against FASTA input.

## Equal-budget multi-scale test (batch 22)
`multiscale_equal_budget.py` spends the same 500 masks on one scale or on several (maximum match lengths 16 to 32) and compares them on the 41 NCTC data
sets (3 mask seeds). The C++ program is run once per data set and seed; a sketch of scale K is the first K bases of the scale-32 sketch (checked), so every
configuration is computed exactly from one y matrix by capping each group of masks at its K. `run` writes `runs/NAME.csv`, `summary` writes the tables
(`results/multiscale_equal_budget/equal_budget_summary.md`, with paired differences and bootstrap intervals over data sets). `multiscale_k64_check.py`
repeats the comparison with Python sketches for scale 64 on 8 data sets (`k64_check_summary.md`). `tests/test_multiscale_equal_budget.py` checks the arithmetic.

## Simulated reads with both strands (batch 23)
`summarize_sim_rc.py` (unchanged) summarised the PBSIM3 runs of `hpc/submit_simulate.sh`: `results/sim_rc/sim_rc_summary.md` (tables), `sim_rc_summary_long.csv`, and the per-data-set summaries and truth summaries in `results/sim_rc/per_set/`. Four genomes x 3 simulation seeds are in; *P. falciparum* was killed at the 4-hour limit and was resubmitted with 12 hours.


## Mask base orders: 4 cyclic against all 24 (batch 25)
`mask_permutations.py run` compares the current masks (one of 4 cyclic base orders per position) with masks that use any of the 24 orders (C++ mask files with 4 digits per position, see `load_masks` in `mycode/lexic_hash.cpp`), and a padding-only arm (the cyclic orders written as permutations, so only the end-of-read padding changes). 41 NCTC sets; seeds 1-3 (padding arm seed 1). `summary` writes `results/mask_permutations/mask_permutations_summary.md`; `mask_permutations_complexity.py` checks the low-complexity share of the chosen substrings.
Result: no AUPRC difference (mean of top 100, alpha 5 pool: 24 orders minus cyclic -0.0005, 95 % interval -0.0024 to +0.0014; max y -0.0034); the padding fix changes nothing (0.0000). Keep the cyclic masks.

## Simulated reads: P. falciparum (batch 26)
Same test as batch 23 on the P. falciparum 3D7 genome (23.3 Mb, AT-rich), at depth 1 instead of 3 (depth 3 did not finish in the 12 h queue limit): 3 simulations x 3 mask seeds. Results in `results/sim_rc_pfalciparum/` (`summarize_sim_rc.py`); `compare_sim_genomes.py` compares it with the 4 bacteria of batch 23 (`genomes_compared.md`), including the share of true pairs that reach the alpha 5 pool.

## Mask-count sweep (batch 27)
`mask_count_sweep.py run` sketches each NCTC set once with 1000 cyclic masks (seeds 1-3) and scores the nested first 100, 250, 500, 750 and 1000 masks (all pairs with max y >= 14); `timing` runs the C++ program with each count on 4 sets (wall time, memory, alpha 5 pool); `summary` writes `results/mask_count_sweep/mask_count_summary.md`, including the gain split by GC content and by baseline AUPRC.

## Real HiFi and Nanopore reads: results (batch 29)
Six real-read sets made with `prepare_long_reads.py` (E. coli K-12 MG1655: PacBio HiFi bc2008 and the Loman Nanopore 2D reads, 3 windows each, about 1,000 reads at depth 10), evaluated like the simulations (`scorer_ablation.py`, 500 masks, seeds 1-3, alpha 5, as sequenced and as a forward-strand copy). Results in `results/real_reads/` (`summarize_sim_rc.py` per read type, `compare_sim_genomes.py` against the simulations); `scorer_across_data.py` tabulates selected scorers over every data type (`scorers_across_data.md`); `saturation_check.py` counts pairs whose match reaches the sketch length.

## Seed-paper experiments (batch 31)
Plan and decision rules fixed before any result: `PLAN_batch31.md`. Results: `results/batch31/` (E1 `e1/pair_curves_summary.md`, `e1/short400_summary.md`; E2 `e2/e2_summary.md`; E3 `e3_nctc/reductions_summary.md`, `e3_sim/reductions_summary.md`; E4 `e4/e4_summary.md`). Scripts: `error_model.py` (iid error model with substitution share and homopolymer share), `pair_error_curves.py` (E1: pair level, `run` then `summary`), `make_error_grid.py` with `simulate_error_grid.py` (error grids for E2, E3, E4), `reduce_reads.py` and `reduction_study.py` (E3: raw, homopolymer-compressed `hpc` and run-capped `cap2` reads, truth from the original reads via `--truth-fasta`), `tolerant_match.py` (E4: y recomputed from the sketches allowing one substitution, insertion or deletion run). `scorer_ablation.py` now also reports precision at 80 % recall and recall at 90 % precision. Cluster jobs: `hpc/submit_batch31.sh` (hpc/README.md, section G).

## Addendum, 15 Dec 2026: opposite-strand share in the NCTC truth (batch 12)

Batch 12 measured the strand of the pairs listed in each NCTC truth file, and the "at most 1.5 %" holds for those pairs. It does not
describe the reads: the truth comes from the SJS pipeline, which keeps only same-orientation DALIGNER alignments
(`Bacterial_pipeline_part2.py` lines 125 and 148, commit `b8305f3`). Placing the reads on their NCTC 3000 assemblies shows 21–41 %
(median 32 %) of overlapping, uniquely placed pairs on opposite strands in the 38 sets that passed the mapping gate
(`results/offset_validation/README.md`). Whether this changes any benchmark score has not been evaluated.
