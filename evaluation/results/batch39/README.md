# Batch 39 - suffix-array tie fix, scaling with read length, bitmap / suffix-array crossover (9 Dec 2026)

All runs: sandbox with 2 shared CPUs, one thread. Timings are indicative and should be repeated on a quieter machine.

## 1. Suffix array: final scan removed (`mycode/lexic_hash.cpp`, end of `sa_descend`)
After MAX_K bases every start left in the range has the same key and length MAX_K. The sort key orders such entries by start, so
`start[lo]` is the smallest one. The O(n) scan of the range (worst case: a homopolymer) is replaced by `return R.start[lo]`.
- `tests/test_sketch_impl.cpp` (84,000 pairs) now also checks that `sa_descend` returns the **same start** as the reference
  (`extend_candidates`), not only the same sketch, and the same start as the old scan. The old scan also checks that every tie
  has length MAX_K and an equal key. ALL PASS.
- `tests/test_sketch_impl.py` (synthetic end-to-end, sa and bitmap): ALL PASS.
- `sa_new_vs_old.csv`: new sa vs batch 38 sa on the 41 NCTC sets, 500 masks, with and without reverse complements: 82 of 82
  byte-identical (sketches.txt and pairwise_results.txt).
- `identical_ref_nctc41.csv`: new sa and bitmap vs ref directly, same 82 runs : 164 of 164 byte-identical (82 sa, 82 bitmap).

## 2. Scaling with read length (`evaluation/bench_sketch_scaling.cpp`)
Sketch of one strand only (index build and per-mask search, steady_clock), 100 random cyclic masks, read lengths 1k-100k, six read
kinds (random; biased 0.4/0.4/0.1/0.1; prefixes of NCTC1080 reads, up to 20k; exact tandem repeat of a 7-base unit; the same with
1% substitutions; homopolymer). Every implementation's sketches are checked against ref's before they are timed. Three repeats
(`scaling_timing_r*.csv`); medians in `scaling_median.csv`.
- `scaling_slopes.csv`: slope of log(time) on log(n).
- `scaling_stats.csv`: from ref's first phase, mean survivors per depth (0 after the search stops), mean depth reached,
  candidates handed to `extend_candidates`, depth reached by the tie-break.
- `scaling_crossover.csv`: masks per read above which sa (build + search) is cheaper than bitmap.

## 3. Crossover on the 41 NCTC sets (`evaluation/time_sketch_impls.py --skip-baselines`)
bitmap and sa at 100, 200, 300, 400, 500 masks, no reverse complements, three repeats (`crossover_r*.csv`, combined in
`crossover_nctc41_raw.csv`); whole-run wall time and the program's own "Sketching took" time.
- `crossover_nctc41_summary.csv`: medians over sets and the number of sets where sa is faster.
- `crossover_nctc41_perset.csv`: per set, straight lines of sketch time against masks and where they cross.

Summaries: `python3 evaluation/summarize_batch39.py evaluation/results/batch39`.
