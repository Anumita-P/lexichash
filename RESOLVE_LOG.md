# Resolve log

Running record of every code change made while resolving the open items before the arXiv paper.
One section per batch (= one branch / pull request). For each change: the file, the exact lines,
whether it was added, edited or removed, what it does, and why.

**How to read the line numbers.** They refer to the file as it is at the end of that batch's branch
(the "new" numbering). Where a line was replaced, the old line number is given as well
(`old L242 -> new L242`). Later batches can shift these numbers, so use the batch's branch or commit to look them up.

**Change types:** ADD = new lines, EDIT = existing lines changed, DEL = lines removed, NEW FILE = whole file is new.

---

## Batch 1 - branch `resolve-batch1`
Commit `0289628` (code). Resolve-list items covered: 1 (same-mask equivalence test), 5 (exp-decay loop bug), 6 (alpha cast bug).

### 1.1 Python: `alpha` cap must be an integer (5 copies)
Function: `pairwise_comparison`. The line `n_pairs = n_seq * alpha if alpha is not None else ...` became
`n_pairs = int(n_seq * alpha) if alpha is not None else ...`.

**Why:** with a fractional alpha (for example alpha = 2.5 and an odd number of sequences) `n_seq * alpha` is a float.
That float is later used as a cap on the number of pairs, so the cap did not behave correctly for fractional products.
Casting to `int` makes the cap an exact integer count in every case.

**Checked against the upstream code (gcgreenberg/LexicHash, 3 Dec 2026), so the paper can state it exactly.** Upstream `LexicHash.py` L231 is
`n_pairs = n_seq * alpha if alpha is not None else np.inf` and `run_module.py` L38 declares `--alpha` as `type=float`. The only stop in
`bottom_up_pair_aggregation` (L330) is `if len(pair_match_lens) == n_pairs: return`. A length is an int, so the stop fires only when `n_seq * alpha`
is a whole number. Run on upstream's function with 7 reads that all share a set at every length (21 possible pairs): alpha 1.0 returns 7 pairs,
alpha 2.0 returns 14, alpha 2.5 (cap 17.5) returns all 21, alpha 1.5 (cap 10.5) returns all 21. So the report's statement is correct: for a
non-integer `n_seq * alpha` the cap is never reached and every pair found by the prefix trees is returned. It does not affect integer alpha
(the usual 1, 5, 10) or an even read count with alpha 0.5, 1.5, 2.5.

| File | Lines | Type |
|---|---|---|
| `LexicHash-main/LexicHash/LexicHash.py` | L242 (old L242) | EDIT |
| `LexicHash_1/LexicHash/LexicHash/LexicHash.py` | L240 (old L240) | EDIT |
| `LexicHash_1orig/LexicHash/LexicHash/LexicHash.py` | L240 (old L240) | EDIT |
| `experiment with lexichash/LexicHash-main/LexicHash/LexicHash.py` | L405 (old L405) | EDIT |
| `mycode/le.py` | L231 (old L231) | EDIT |

### 1.2 Python: exp-decay score looped over the wrong range
File: `experiment with lexichash/LexicHash-main/LexicHash/LexicHash.py`

| Lines | Type | Change | Why |
|---|---|---|---|
| L574 (old L574) | EDIT | `def expdecayscore(y_score, decay)` -> `def expdecayscore(y_score, decay, top_k=100)` | The 100 was hard-coded in the loop. It is now a parameter so the scorer can be varied in the ablation. |
| L575-L579 | ADD | Docstring explaining the score: sort the match lengths in descending order and weight the i-th largest by `(1 - decay) ** i`. | The score was undocumented. |
| old L577-L582 -> new L581-L583 | EDIT / DEL | Removed the debug comment, `n = len(...)` and blank lines, and replaced `for i in range(max(n,100))` with `for i in range(min(len(revsorted_y_score), top_k))`. | `max(n,100)` runs at least 100 iterations, so it crashed with an `IndexError` whenever there were fewer than 100 hashes. It also never took only the top-k as intended. `min` is what was meant. |
| L586 | ADD | Blank line before the next import. | Formatting only. |
| L589 (old L587) | EDIT | `def refine_match_pairs(pair_match_lens, sketches)` -> `def refine_match_pairs(pair_match_lens, sketches, decay=0.1, top_k=100)` | `decay` and `top_k` were hard-coded inside; the new defaults keep the old behaviour (decay 0.1). |
| L607 (old L605) | EDIT | `expdecayscore(y_score, 0.1)` -> `expdecayscore(y_score, decay, top_k)` | Passes the new parameters through. |

### 1.3 C++: seeded masks and mask files, so C++ and Python can use identical masks
File: `mycode/lexic_hash.cpp` (CRLF line endings kept as in the original)

| Lines | Type | Change | Why |
|---|---|---|---|
| L48-L50 | ADD | Globals `long long mask_seed = -1;` and `string mask_file_path;` | Hold the new `--seed` and `--mask_file` options. Seed -1 means "random as before". |
| old L51-L52 -> new L54-L61 | EDIT | In `get_masks`: `mt19937 gen(rd())` became `mt19937 gen;` followed by an if/else. If `mask_seed >= 0` the generator is seeded with it, otherwise with `random_device` as before. | Makes runs reproducible. Without a seed the behaviour is unchanged. |
| L73-L119 | ADD | New functions `load_masks(path, max_k, masks)` and `save_masks(path, masks)` and the comment describing the format (one mask per line, `max_k` characters of 0-3). `load_masks` strips trailing CR/space, skips blank lines, and exits with an error for a wrong line length or a character outside 0-3. | The Python and C++ programs draw random numbers differently, so the only way to compare them is to give both the same masks. |
| L756-L763 | ADD | Parsing for `--seed N` and `--mask_file PATH` in `main`. | Exposes the above on the command line. |
| L786-L798 | ADD | Validation `1 <= max_k <= 32` and `1 <= min_k <= max_k`, then `MIN_K = min_k; MAX_K = max_k;` | **Bug fix.** The sketching code reads the upper-case globals `MIN_K`/`MAX_K` (14 and 32), so `--min_k` and `--max_k` had no effect on hashing and gave silently inconsistent results. `max_k > 32` cannot work because k-mers are packed into 64 bits, so it is now rejected. |
| old L753 -> new L830-L844 | EDIT | `masks = get_masks(n_hash, max_k)` became: load masks from `--mask_file` if the file exists (and set `n_hash` to the number loaded); otherwise generate them and, if a path was given, save them to that file. | Lets one run write the masks and the other read the same file. |

### 1.4 New test: same masks, same results?
| File | Lines | Type | What / why |
|---|---|---|---|
| `tests/equivalence_py_vs_cpp.py` | L1-L142 | NEW FILE | Writes one shared mask file, runs the Python sketching and pairwise comparison and the C++ program on it, then compares the sketch matrices and the selected pair sets. Prints IDENTICAL or DIFFERENT. This is the evidence that the C++ port is a faithful reimplementation, which the paper needs. |
| `tests/README.md` | L1-L43 | NEW FILE | How to run the test, the new flags, and the results table (identical on NCTC1080 in every configuration tried). |

### 1.5 Not changed in this batch
- The other copies of `LexicHash.py` do not contain `expdecayscore`, so 1.2 applies only to the experiment copy.
- No change to the scoring, the pair selection, or the output format.

---

## Batch 2 - branch `resolve-batch2` (starts from `resolve-batch1`)
Resolve-list item covered: 7 (C++ input handling: gzip, N bases, short reads, shared-map race).
Line numbers below are for `mycode/lexic_hash.cpp` on this branch. Batch 1 additions earlier in the file moved down (for example `get_masks` is now at L98).

### 2.1 C++: read gzip-compressed FASTA directly
| Lines | Type | Change | Why |
|---|---|---|---|
| L3 | ADD | `#include <zlib.h>` | `gzopen` / `gzgets` read both plain and gzip files with one code path. |
| old L18-L44 -> new L33-L93 | EDIT | `read_fasta` rewritten: `ifstream` replaced by `gzFile fp = gzopen(...)` (L41), a 1 MiB read buffer (`gzbuffer`, L46) and a line reader built on `gzgets` (L71-L82) that also copes with long lines, CRLF endings (L50-L51) and a last line with no newline (L81-L82). | The Python code reads `.fasta.gz` directly (`pyfastx`), but the C++ program could only read plain text, so a `.gz` file gave garbage and users had to decompress by hand. Tested: the gzip output is identical to the plain output. |
| `README.md` L9 | EDIT | Added `-lz` to the build command. | zlib must be linked now. |

### 2.2 C++: N and other non-ACGT characters
| Lines | Type | Change | Why |
|---|---|---|---|
| L37-L38, L64-L68 | EDIT (inside the rewritten `read_fasta`) | Each character goes through `BASE_CODE`; lower case is upper-cased and anything that is not A, C, G or T is dropped. | **Bug fix.** Before, an `N` (or any IUPAC code) was looked up with `BASE_TO_INT[c]`, which silently inserted the key with value 0, so every N became an A and created false matches. The Python code (`clean_seqs` in `seq_utils.py`) deletes these characters, so now both agree. |
| L59-L62 | ADD | A sequence line that appears before any `>` header starts a record. | Keeps the old behaviour for header-less files. |

### 2.3 C++: data race on the shared base table
| Lines | Type | Change | Why |
|---|---|---|---|
| L19-L31 | ADD | New read-only `BASE_CODE` array (256 entries, -1 for non-bases). The old `BASE_TO_INT` map (L16-L17) is kept but no longer used for sketching. | **Bug fix.** `to_int_seq` ran inside the OpenMP loop in `sketching()` and called `BASE_TO_INT[c]`. `operator[]` on an `unordered_map` inserts when the key is missing, so several threads could write to the same global map at once when they met an unknown character (undefined behaviour, can crash or corrupt results). A plain array is only read, so it is thread-safe. |
| old L154 -> new L200-L209 | EDIT | `to_int_seq` uses `BASE_CODE` and calls `abort()` with a message if it ever sees a non-base. | After 2.2 this cannot happen, and failing loudly is better than silently treating it as A. |

### 2.4 C++: short reads no longer shift the read numbers
| Lines | Type | Change | Why |
|---|---|---|---|
| old L31 and L41 -> removed | DEL (inside `read_fasta`) | Removed the `if (current_seq.size() >= max_k)` filters that dropped short reads before numbering. | **Bug fix.** The output file lists reads by 1-based number. After a short read was dropped, every later read had the wrong number, so the pairs no longer matched the FASTA record numbers or the ground-truth files used for ROC/PRC evaluation. |
| L85-L91 | ADD | Counts reads shorter than `max_k` (after removing non-ACGT) and prints a warning with the count. | The user should know how many reads are left out. |
| L515 | unchanged | `if (seqs[i].size() < max_k) continue;` in `sketching()` already existed. Short reads now reach this line, get an empty sketch and are skipped; `get_matching_sets` already ignores empty sketches (L684). | A short read keeps its number but never appears in a pair. Note: the Python code instead pads short reads, so it can pair them; this is a known difference for reads shorter than `max_k`. |

### 2.5 New test
| File | Lines | Type | What / why |
|---|---|---|---|
| `tests/test_input_handling.py` | L1-L172 | NEW FILE | Five checks on small synthetic FASTA files: gzip = plain; CRLF and no final newline; N / IUPAC / lower case equal the cleaned read; short read keeps its number (output equals the run without it, shifted by one); `--n_cpu 1` equals `--n_cpu 8` on N-heavy input. |
| `tests/README.md` | L8 (edit), L44-L58 (add) | EDIT / ADD | Added `-lz` to the build line and a section describing the new test and the input rules. |

**Test results.** New binary: all checks pass. The equivalence test against Python (`tests/equivalence_py_vs_cpp.py`, 50 masks, alpha 1) is still IDENTICAL: 0 of 100,300 sketch cells differ, and all 1,003 pairs match. The same input checks on the batch-1 binary: the N check, the short-read check (320 pairs differ) and the gzip check all fail, so the tests catch the bugs.

### 2.6 Not changed / still open
- FASTQ input (the Python code accepts it through `pyfastx`): not supported in C++ yet.
- Short reads are skipped in C++ but padded in Python (see 2.4).

---

## Batch 3 - branch `resolve-batch3` (starts from `main` after batch 2)
Resolve-list items covered: 3 (scorer ablation) and 4 (one 0.2 threshold everywhere). One extra bug found on the way (3.3).
No C++ code was changed in this batch; `mycode/lexic_hash.cpp` is as in batch 2.

### 3.1 One threshold for every evaluation (item 4)
**What was inconsistent.** Four different ways of deciding which read pairs are true overlaps were in use:
`gengraphs.py` passed threshold 0 (every ground-truth alignment counts as true: 5,260 pairs on NCTC1080);
the default of `get_gt_df` / `get_gt_df_nctc` in `metric_utils.py` was 0.3 with a strict `>` (3,335 pairs; this is what
`trymetrics.py` in `LexicHash_1/` and `LexicHash_1orig/` used); the ROC/PRC plot scripts used 0.2 with `>=` (3,857 pairs);
and `test.py` scripts do not threshold at all (top-k overlap with the longest ground-truth alignments).
The LexicHash paper states 0.2 for the alignment fraction `a / (l1 + l2 - a)`, so 0.2 is now used everywhere.
Results from the different scripts could not be compared before.

| File | Lines | Type | Change |
|---|---|---|---|
| `evaluation/lh_eval.py` | L27 | NEW FILE (123 lines) | `THETA = 0.2`, the single definition. The file also holds `load_true_pairs` (L36-L61), `evaluate_arrays` (L87-L115) and the helpers; see 3.2. |
| `LexicHash-main/LexicHash/utils/metric_utils.py`, `LexicHash_1/LexicHash/LexicHash/utils/metric_utils.py`, `LexicHash_1orig/LexicHash/LexicHash/utils/metric_utils.py`, `experiment with lexichash/LexicHash-main/LexicHash/utils/metric_utils.py` | L12, L16, L19, L26 (same lines in all four) | EDIT | L12 and L19: `min_theta=0.3` -> `min_theta=0.2`. L16 and L26: `thetas > min_theta` -> `thetas >= min_theta`. These are copies of the original LexicHash code, so they now differ from upstream here on purpose. |
| `LexicHash-main/LexicHash/gengraphs.py` | L19 | EDIT | `get_gt_df(gt_path, seq_lens, 0)` -> `get_gt_df(gt_path, seq_lens)` (default 0.2). |
| `test accuracy/roc_prc/plot.py` | L25-L28 | EDIT | Replaced the literal `jaccard_threshold = 0.2` by an import of `THETA` (L25-L27) and `jaccard_threshold = THETA` (L28). The value is the same; the source is now shared. |
| `test accuracy/roc_prc/plot copy.py` | L38-L41 | EDIT | Same change. |
| `comparisons/expwala/plot copy.py` | L9-L11 (add), L36 (edit) | EDIT | Import of `THETA`; `if jaccard >= 0.2` -> `if jaccard >= THETA`. |
| `comparisons/multipleruns/plot copy.py` | L9-L11 (add), L39 (edit) | EDIT | Same change. |
| `tests/test_threshold_consistency.py` | L1-L66 | NEW FILE | Fails if any `metric_utils.py` default differs from `THETA`, if a strict `>` is used, if a script passes an explicit threshold to `get_gt_df`, or if a plot script has its own literal. It fails on the old code and passes now. |

**Not changed.** The `test.py` scripts (`test accuracy/`, `comparisons/*/`, `othermetric/`) report "top-k predicted pairs that are among the
top-k longest ground-truth alignments". That is a different metric and has no threshold; keep it separate from ROC/PRC in the report.
`plot.py` computes ROC/PRC only over the predicted pairs, so its curves stop early and the AUC is not comparable with `evaluation/lh_eval.py`
(which counts all pairs). `pr_vs_k(..., thresh=300)` in `metric_utils.py` is the alignment-score threshold from the paper for a different plot and is left as is.

### 3.2 Shared evaluator and scorer ablation (item 3)
| File | Lines | Type | What / why |
|---|---|---|---|
| `evaluation/lh_eval.py` | L1-L123 | NEW FILE | Ground truth (alignment fraction >= 0.2) and metrics: ROC-AUC, PR-AUC, precision among the n_true best pairs. All C(n,2) pairs are included; pairs not returned count as score 0. Self-alignments (a read aligned to itself) are ignored; the P. falciparum ground truth has 911 of them above the threshold. |
| `evaluation/scorer_ablation.py` | L1-L275 | NEW FILE | Compares max y, exp-decay (8 decays x 5 top_k), mean of top-k, count of masks with y >= t, and a likelihood-style sum, on the pairs the pipeline returns (alpha = 1, 2, 5, 10) and on all pairs, with and without reverse complements. Sketches and candidate pairs come from the C++ program. |
| `evaluation/summarize_ablation.py` | L1-L106 | NEW FILE | Turns the CSV into the Markdown report. |
| `evaluation/README.md` | L1-L59 | NEW FILE | How to run it and how to read it. |
| `evaluation/results/scorer_ablation_NCTC1080.{csv,md}` | - | NEW FILES | 5 seeds without reverse complements; reverse-complement settings for seed 1 only (6 times slower). 500 masks. |
| `evaluation/results/scorer_ablation_Pfalciparum.{csv,md}` | - | NEW FILES | 2 seeds, reverse complements on and off, 200 masks, alpha 2, 5, 10 (all-pairs pool skipped for time). |
| `tests/README.md` | L8 and L60-L71 | EDIT / ADD | Documents the new tests. |

**Checks of the ablation code.** Vectorised match lengths: 0 mismatches against `yscore()` in the Python code (6,000 values). Vectorised exp-decay:
max difference 6e-14 against `expdecayscore()`. Evaluator: perfect scores give AUROC and AUPRC 1.0, random scores give 0.51 and the prevalence.
The sparse evaluator gives the same numbers as the dense one on synthetic data with many ties.

### 3.3 Bug: exp-decay re-ranker used the wrong sketch rows for reverse-strand pairs
File: `experiment with lexichash/LexicHash-main/LexicHash/LexicHash.py`

| Lines | Type | Change | Why |
|---|---|---|---|
| L59 | EDIT | `refine_match_pairs(pair_match_lens, sketches)` -> `refine_match_pairs(pair_match_lens, sketches, n_seq=n_seq)` | The function needs the number of reads to find the reverse-complement rows. |
| L589 | EDIT | Added parameter `n_seq=None`. | Same. |
| L595-L598 | ADD | Docstring lines for `sketches` (2*n_seq rows when reverse complements are on) and `n_seq`. | |
| L609-L622 | EDIT | New branch: with reverse complements, a '+' pair uses rows (a, b) and (a', b'), a '-' pair uses rows (a, b') and (a', b) (a' = row of the reverse complement), per mask the larger match. The old single call `yscore(ind1, ind2, sketches)` stays as the else branch (L622). | **Bug fix.** The pair key holds read numbers below n_seq, so the old code always compared the forward rows of the two reads. For a '-' pair (read on one strand, mate on the other) that is the wrong comparison. This is the same rule the pair search uses (`bottom_up_pair_aggregation`). |
| `tests/test_refine_strand.py` L1-L39 | NEW FILE | | Hand-built sketches with a perfect '-' overlap: the pair scores the maximum with the fix and fails on the old code (TypeError, no `n_seq`). The fixed Python function also agrees with the vectorised scorer to 1e-13 on 600 real P. falciparum candidate pairs. |

### 3.4 Results (what the ablation shows)
Numbers are AUPRC, mean +- std over mask seeds, ground truth theta >= 0.2. Full tables: `evaluation/results/*.md`.

**NCTC1080, no reverse complements, 5 seeds, 500 masks.** The pairs the pipeline returns contain 23.7% (alpha 1), 46% (alpha 2), 95.3% (alpha 5) and 98.6% (alpha 10) of the true pairs.

| Pool | max y | exp-decay, as in code (decay 0.1, top_k 100) | exp-decay, best of grid (decay 0.01; top_k all / 100 / 50) | mean of top-k y, best k (100 / 100 / 50) |
|---|---|---|---|---|
| alpha 1 | 0.221 +- 0.002 | 0.240 +- 0.002 | 0.241 +- 0.001 | 0.241 +- 0.001 |
| alpha 5 | 0.825 +- 0.007 | 0.915 +- 0.005 | 0.930 +- 0.004 | 0.932 +- 0.004 |
| all pairs | 0.846 +- 0.006 | 0.948 +- 0.002 | 0.960 +- 0.001 (top_k 50) | 0.961 +- 0.001 (top_k 50) |

**P. falciparum, 2 seeds, 200 masks, alpha 10** (the pool contains 39% to 58% of the true pairs depending on the setting).

| Setting | max y | exp-decay (0.1, 100) | best exp-decay | mean of top-k |
|---|---|---|---|---|
| reverse complements, strand-aware rows (fixed) | 0.124 +- 0.059 | 0.461 +- 0.056 | 0.473 +- 0.059 | 0.470 +- 0.060 |
| reverse complements, forward rows only (old code) | 0.120 +- 0.057 | 0.298 +- 0.057 | 0.317 +- 0.055 | 0.313 +- 0.055 |
| no reverse complements | 0.083 +- 0.045 | 0.270 +- 0.036 | 0.277 +- 0.035 | 0.272 +- 0.033 |

**Conclusions that the data support.**
1. A score that uses many masks beats the original max-of-masks score on both datasets, in every seed: +0.09 AUPRC at alpha 5 on NCTC1080 and +0.34 (strand-aware, alpha 10) on P. falciparum.
2. The exponential weighting itself is not what helps. A plain mean of the top-k matches does as well (within 0.005 AUPRC in every setting), and on NCTC1080 AUPRC rises monotonically as the decay gets smaller (best at the smallest value tried, 0.01, where the weights are nearly flat). The paper should say "aggregating evidence over many masks", not claim a benefit of the exponential form, unless a further experiment shows one. The default `decay = 0.1` is slightly worse than 0.01 on NCTC1080 (-0.015 AUPRC at alpha 5).
3. The gain depends on the pool. At alpha 1 only 24% of the true pairs are inside the pool on NCTC1080, so AUROC cannot move and AUPRC gains only +0.02. The scorer matters most when alpha is 5 or more.
4. The strand fix (3.3) matters on mixed-strand data: +0.16 AUPRC at alpha 10 on P. falciparum. On NCTC1080 it makes no difference because the data are effectively single-strand (all ground-truth lines are '+', and for 97.6% of the true pairs the same-strand sketches give the longer match). Running with reverse complements on a single-strand dataset costs a lot there (seed 1, alpha 5, max y: 0.83 without vs 0.38 with strand-aware rows), because the reverse strand adds chance candidates.
5. The count-of-masks and likelihood-style scores are not better than exp-decay.

**Limits.** "Best of grid" is chosen on the same data. P. falciparum has only 2 seeds with a large spread between them (std about 0.05), the NCTC1080 reverse-complement settings only 1 seed, and 200 masks were used on P. falciparum (500 on NCTC1080). The E. coli dataset for the runtime benchmark would be a third check.

---

## Batch 4 - branch `resolve-batch4` (starts from `main` after batch 3)
Resolve-list items covered: 9 (mask strategies) and 10 (multi-scale).

### 4.0 What was found (before any change)

Mask strategies (`experiment with lexichash/LexicHash-main/LexicHash/LexicHash.py`, L226-L392):
1. **None of the five strategy functions is called anywhere.** `find_overlaps` (L45) always calls `get_masks`
   (random). The results in `othermetric/` were made with hand-edited copies, use the global numpy random state and
   no seed, so they cannot be reproduced from the repo. `othermetric/test.py` also ranks pairs by an integer match
   length with thousands of ties (the `kmax32` files hold 17,000-27,000 pairs, most with length 14-16), so its
   "top-k" numbers depend on the order of lines in the file.
2. **`get_masks_freq_weighted` is not inverse-frequency.** It gives every k-mer *occurrence* the weight
   `1/(count+1)`; a k-mer seen `c` times is therefore drawn with probability proportional to `c/(c+1)`, which is
   close to uniform over occurrences (it even prefers repeated k-mers slightly). On NCTC1080 the mean count of a
   drawn k-mer is 1.00-1.01: with noisy long reads almost every 32-mer occurs once, so even a correct
   inverse-frequency sampler has almost no frequency signal to use there.
3. **`get_masks_cluster_gc` splits reads at a fixed GC of 0.5.** On NCTC1080 only 6 of 1,003 reads are above 0.5
   (mean GC 0.39), so half of all masks came from 6 reads. On P. falciparum (mean read GC 0.24) only 1.2% of the 2,000 reads are above 0.5.
4. **`get_masks_progressive_refresh` is not a rolling buffer** (the report says it is) and not "70% from the full
   dataset": it takes one 32-mer from each of the *first 300 reads*, draws 30% of the masks from them *with
   replacement* (duplicates: on average 468 unique masks of 500) and fills the rest with purely random masks.
5. The report says masks were "implemented in Python" and tested "with nhash = 20 on 2,000 pairs"; the 20-mask
   comparison has a standard deviation of about 0.02 AUPRC between seeds, so single runs cannot rank strategies.

Multi-scale (`LexicHash_1/LexicHash/run_module.py`):
6. **The stages in the code are not the stages in the report.** Report: (127,256), (63,128), (31,64), (14,32).
   Code: (63,128) 700 masks, (31,64) 600, (14,32) 600, (13,16) 400. There is no (127,256) stage, and stage 4
   (13-16) lies inside the range of stage 3 (14-32).
7. **The merge keeps the maximum raw match length over stages**, so scores from different scales (up to 128 vs up
   to 16) are compared directly, and the merged score has only 56-58 distinct values over 502,503 pairs.
8. **Total masks are 2,300 against 500 for the naive method**, so any comparison to naive LexicHash mixes "more
   scales" with "more masks".
9. `merge_prediction_files` loops over every row with `iterrows()` (slow for million-row stage files).

### 4.1 Python: inverse-frequency weights per distinct k-mer
File `experiment with lexichash/LexicHash-main/LexicHash/LexicHash.py`, function `get_masks_freq_weighted`.
EDIT old L277-L278 -> new L277-L281 (comment, `distinct = list(kmer_counts.keys())`, `weights = np.array([1.0 / kmer_counts[k] for k in distinct])`),
EDIT old L281 -> new L284 (`np.random.choice(distinct, ...)`).

**Why:** the weights are now one per distinct k-mer and proportional to `1/count`, which is what the report describes.
Checked by `tests/test_mask_strategies.py` (toy reads with known counts: share of count-1 k-mers 0.422 with the old code against the
expected 3/7, 0.657 with the new code against the expected 2/3).

### 4.2 Python: GC split at the median read GC
Same file, function `get_masks_cluster_gc`. EDIT old L298 -> new L301-L305 (median threshold `threshold = float(np.median(gcs))`) and
EDIT old L303 -> new L310 (`gc_content > threshold`).

**Why:** both pools are populated. Test: with 6 GC-rich reads out of 200, the old code took 51% of its masks from those
6 reads, the new code 3%.

### 4.3 Python: vectorised merge of the stage files
File `LexicHash_1/LexicHash/run_module.py`, function `merge_prediction_files`. EDIT old L47-L56 -> new L47-L55 (CRLF file).
The row loop became `pd.concat` + `groupby(["i1","i2","direction"]).score.max()`. **Why:** same rows, much faster.
`tests/test_merge_stages.py` compares old and new on 4 random stage files (5,785 merged rows, identical).

### 4.4 NEW FILE `evaluation/mask_strategies.py` (227 lines)
All nine strategies (random, blend, invfreq_orig, invfreq_fixed, solid, gc_orig, gc_median, mutated, buffered) as functions
of `(reads, n, max_k, rng)`, reproducible from a seed, plus `write_mask_file` for `lexic_hash --mask_file`.
`invfreq_orig` and `gc_orig` are ports of the old code, kept so the old behaviour can be compared with the fix.
`solid` (uniform over distinct k-mers seen in at least 2 reads) is a control.

### 4.5 NEW FILE `evaluation/mask_ablation.py` (106 lines)
For each strategy and seed it writes the masks, runs the C++ binary with them, scores all pairs and the alpha*n candidate pairs
with max y and exp-decay (0.1, 100) and evaluates with `lh_eval.py`. Results: `evaluation/results/mask_ablation_NCTC1080_h{20,500}.{csv,md}`.

### 4.6 NEW FILE `evaluation/multiscale_eval.py` (218 lines)
Re-creates the four stages of `run_module.py` with exact, vectorised y-values (sketches follow `lexicographic_first`),
including the per-stage `min_k` and alpha*n pool, and the max merge; plus controls with the same number of masks at one scale,
and a pooled exp-decay merge. Results: `evaluation/results/multiscale_NCTC1080.{csv,md}`.

### 4.7 NEW FILES `evaluation/summarize_batch4.py` (69 lines) and tests
`tests/test_mask_strategies.py` (175 lines), `tests/test_multiscale_sketch.py` (71 lines; `lexicographic_first` equals brute force in 160 of 160 cases for
k 16-128, `y_all_pairs` equals the base-by-base prefix in all values), `tests/test_merge_stages.py` (62 lines).

### 4.8 Results

NCTC1080, no reverse complements, ground truth theta >= 0.2, AUPRC, mean +- std over seeds. Full tables with intervals: `evaluation/results/*.md`.

**Mask strategies, 500 masks, 5 seeds (the real operating point).** Every strategy is within 0.01 AUPRC of random masks with max y
and within 0.005 with exp-decay (all intervals for the difference to random contain 0 except `gc_orig` with max y, -0.006 [-0.011, -0.002],
and `buffered` with exp-decay, -0.003 [-0.006, -0.000]).

| score, pool | random | invfreq_orig | invfreq_fixed | gc_orig | gc_median | blend | mutated | buffered | solid |
|---|---|---|---|---|---|---|---|---|---|
| max y, all pairs | 0.852 | 0.851 | 0.845 | 0.845 | 0.846 | 0.843 | 0.848 | 0.847 | 0.832 |
| exp-decay, all pairs | 0.951 | 0.953 | 0.953 | 0.952 | 0.953 | 0.951 | 0.951 | 0.948 | 0.951 |
| exp-decay, alpha 5 pool | 0.922 | 0.920 | 0.920 | 0.920 | 0.917 | 0.920 | 0.922 | 0.917 | 0.903 |

**Mask strategies, 20 masks (the setting of the report), 20 seeds.** Std between seeds is about 0.02, so the ranking is noisy.
With all pairs scored, no strategy beats random (0.455 max y, 0.491 exp-decay); `gc_orig` is worse by 0.025 [0.007, 0.042] (max y) and
0.022 [0.008, 0.036] (exp-decay), `invfreq_orig` by 0.017 / 0.018, and `mutated` by 0.012 [-0.001, 0.024] / 0.013. Only inside the alpha-5 candidate pool do masks made of
k-mers that occur in at least two reads help (`solid`: +0.016 / +0.022 over random, intervals above 0).

**Multi-scale, 3 seeds, 500 masks single-scale baseline against 2,300 masks.**

| method | masks | AUPRC |
|---|---|---|
| multi-scale as coded (max of reported lengths) | 2300 | 0.858 +- 0.004 |
| stage 1 alone (k 63-128) | 700 | 0.010 (returns no pair at all: noisy reads almost never share 63 bases) |
| stage 2 alone (k 31-64) | 600 | 0.395 |
| stage 3 alone (k 14-32) | 600 | 0.851 +- 0.013 |
| stage 4 alone (k 13-16) | 400 | 0.642 |
| single scale k=32, max y | 500 / 2300 | 0.849 / 0.836 |
| single scale k=32, exp-decay (0.1, 100) | 500 / 2300 | 0.949 / 0.941 |
| multi-scale, y/max_k pooled over all masks, exp-decay (0.1, 100) | 2300 | 0.960 +- 0.002 |

**Conclusions that the data support.**
1. The mask strategies do not matter at 500 masks, and the report's statement that the mutated strategy is slightly better than random is
   not supported (-0.003 [-0.008, 0.002] with max y; -0.012 with 20 masks). The honest statement for the paper is "no tested strategy differs from random masks".
2. The idea behind inverse-frequency and GC sampling does not apply to this data: almost every 32-mer occurs once, and one dataset has almost no GC spread.
   Both original versions were also implemented incorrectly (4.0, items 2 and 3); after the fix they are still not better than random.
3. Multi-scale as coded gives 0.858 against 0.849 for naive max-y with 500 masks, but its own k=14-32 stage (600 masks) gives 0.851, i.e. the gain is the extra
   masks of one stage. Stage 1 is empty on this data, stage 2 is poor, the max merge compares match lengths on different scales and creates ties.
   Merging the same information with exp-decay after scaling by max_k gives 0.960 (+0.011 over the best single-scale exp-decay, 0.949), a real but small gain
   that needs the y-values of every mask, which `run_module.py` does not keep.

**Limits.** NCTC1080 only (no reverse complements). P. falciparum was not run: with reverse complements the 9 strategies x seeds would take about 6x longer
and its GC spread is even narrower (1.2% of reads above 0.5). Multi-scale has 3 seeds. The multi-scale pool emulation breaks ties at random, which is how
the original prefix-tree step behaves only on average. The best-of-grid style choice was not used here (one fixed scorer, exp-decay 0.1 / 100).
**Not changed:** the multi-scale max merge in `run_module.py`, the strategy functions that are still not wired into `find_overlaps`
(no `--mask_strategy` option yet); both are decisions for item 11 (what the paper claims).

<!-- Add each new batch below this line using the same layout. -->

---

## Batch 5 - branch `daligner-ground-truth` (resolve item 2, first part: ground truth)
The E. coli runtime benchmark needs a DALIGNER ground truth. The paper gives only the tool (DALIGNER for the NCTC data sets,
minimap2 for P. falciparum) and the threshold (alignment fraction >= 0.2), not the DALIGNER parameters or how the alignment length
`a` is measured.

| File | Lines | Type | What / why |
|---|---|---|---|
| `evaluation/daligner_ground_truth.py` | L1-L180 | NEW FILE | Converts `LAshow` output to the tab-separated `i j a strand` file LexicHash reads (0-based read numbers, `a` in bases). `--calibrate` tries 16 definitions (same-strand only or both; length of the A interval, the B interval, their mean or maximum; longest alignment or sum of the pieces per pair) against the shipped `NCTC1080_daligner_ground_truth.txt` and prints, for each, the number of true pairs (theta >= 0.2), the overlap with the shipped set (Jaccard) and the share of pairs with an identical length. This shows whether the DALIGNER settings reproduce the paper's ground truth before the same recipe is used on E. coli. Tested on 6 pasted `LAshow` lines only (parsing; the first line reproduces `0 22 3395.0 +`). |

Finding while testing: with default DALIGNER settings the pair (reads 1, 307) has a single alignment of 2,402 bases, whereas the shipped file has 3,969.0, so the shipped file was probably made with other settings or another length definition; the calibration run on the full NCTC1080 output decides this.

Result of the first calibration run on the full NCTC1080 DALIGNER output (default `daligner -T4`; 19,032 alignment lines parsed, 7,424 of them reverse-complement):
best definition = same-strand alignments only, `a` = length of the interval on read A, sum over the pieces of a pair: 3,694 of the shipped file's 3,857 true pairs are reproduced
(Jaccard 0.956; 163 missing, 6 extra), median length ratio 1.000, identical length for 52.8 % of the common pairs.
Added in the same branch: `--diagnose` (lists true pairs of the reference that are missing from the new file and says whether DALIGNER found no alignment or a shorter one)
and a warning that lists lines of the `LAshow` output the pattern did not recognise (the first run parsed 19,032 of 19,250 records).
Second calibration step (same branch): `--diagnose` showed that the 218 unparsed lines are those with a read number >= 1,000, which LAshow prints with a thousands separator (`1,002.1`); the pattern now accepts `[\d,]+` for both read numbers (about 1 % of the records, all involving the last 3 reads, so it explains some of the 58 pairs "with no alignment at all"). It also showed that for 105 true pairs the shipped length is clearly longer than the sum of the DALIGNER pieces (for example reads 30 and 459: 9,516 against 2,388), so a third way of combining the pieces was added: `--agg span` (from the start of the first piece to the end of the last piece on each read). The calibration table now has 24 rows.

Calibration result after the parameter sweep (NCTC1080, `daligner -T4`, strand n, a = A interval, best of sum/span):
default 0.966 (3,738 true pairs against 3,857 in the shipped file); `-l500` 0.972 (3,871 true pairs, 53 missing, 67 extra); `-h25` 0.967.
`-e` below 0.70 is rejected by DALIGNER ("Average correlation must be in [.7,1.)"), so those sweep runs were invalid.
No setting reproduces the shipped lengths exactly (about 50 % of common pairs have an identical length), so tuning was stopped: the remaining difference is small.

What the supplement says (Supplementary Section B, "Experiment Details"): NCTC data sets use about 1,000 reads picked so that each read has at least 5 significant DALIGNER overlaps, ground truth by DALIGNER at theta = 0.2 (no DALIGNER parameters given); P. falciparum ground truth by minimap2 2.17 (mapping quality 60; 2,000 reads with degree >= 40); the E. coli data set (SRR11434956, PacBio RS II, 144,238 reads; 113,378 after removing reads with more than 30 % error with fastq-filter) is used only for the runtime and memory comparison, so the runtime benchmark (resolve item 2) needs no ground truth. Paper section 3.2: 100 hash functions, k = 12 for MinHash, kmax = 32 for LexicHash, top T = 5n, 80 CPUs, data sets of 10, 30, 50, 70 and 90 thousand reads (down-sampled) plus the full set; reported full-set cost: LexicHash 100.1 CPU-min and 515.7 MB, MinHash 339.3 CPU-min and 1.95 GB (one CPU).


---

## Batch 7 - branch `multi-nctc` (starts from `daligner-ground-truth`; resolve items 11 and 2 scope: more than one NCTC data set)
Mail thread (11 Nov and 2 Dec 2025): the paper evaluates 40 NCTC data sets; we had only NCTC1080 and P. falciparum, and Grant Greenberg advised more data for a full paper.
The Spectral Jaccard Similarity repository (github.com/TavorB/spectral_jaccard_similarity) holds, for 41 NCTC data sets, the filtered reads (`filtered_fasta/`, about 1,000 reads each, 512 MB in all) and the DALIGNER ground truth (`groundTruths/`, 9.6 MB), so no DALIGNER run is needed for them. Checked on NCTC1080: its reads are identical to `LexicHash-main/data/NCTC1080/NCTC1080_reads.fasta.gz`, and its ground truth is the file in this repository with 1-based read numbers and two extra columns (the read lengths): all 10,514 lines identical after subtracting 1.

| File | Lines | Type | What / why |
|---|---|---|---|
| `evaluation/multi_dataset_eval.py` | L1-L222 | NEW FILE | Converts each ground truth (1-based, 5 columns -> 0-based `i j a +`), runs `evaluation/scorer_ablation.py` on every data set (resumable), and writes `multi_dataset_summary.md`, `multi_dataset_long.csv` and `multi_dataset_auprc.png`: per pool (all pairs, alpha x n pairs) the mean AUROC / AUPRC of max-y, exp-decay (0.1, top 100) and the mean of the top 100, the paired difference to max-y with a bootstrap interval over data sets, the number of data sets that improve, and a per-data-set table with reads, mean read length, GC and number of true pairs. Tested on NCTC1080 and NCTC129 (100 masks, 1 seed). |


---

## Batch 8 - branch `ecoli-benchmark` (starts from `multi-nctc`; resolve item 2: E. coli runtime benchmark)
Supplement, "Escherichia coli Dataset": SRR11434956, 144,238 reads, reads with more than 30 % error removed with fastq-filter -> 113,378 reads; used only for runtime and memory (no ground truth). Main text Section 3.2: 10/30/50/70/90 thousand-read downsamples and the full set, 100 hash functions, T = 5n, MinHash k = 12, k_max = 32; full set on one CPU: LexicHash 100.1 CPU-min / 515.7 MB, MinHash 339.3 CPU-min / 1.95 GB. Figure S7 uses k_min = 16.

| File | Lines | Type | What / why |
|---|---|---|---|
| `evaluation/ecoli_runtime_benchmark.py` | L1-L269 | NEW FILE | `prepare`: streams the .fastq.gz once, removes reads whose average error rate (mean of 10^(-Q/10), Phred+33) is >= 0.3, writes `filtered.fasta`, prints the kept count next to the paper's 113,378 and the counts for other thresholds (fastq-filter may define the average differently; a different count is reported, not hidden). `run`: seeded nested random subsets (10k...90k, 0 = all), runs the C++ program (`cpp`), the original Python LexicHash (`py_lexichash`) and Python MinHash (`py_minhash`, k = 12) each on ONE CPU with 100 hashes and alpha 5; CPU time (user + system) and peak memory from the kernel accounting of the child (`os.wait4`), plus wall time; results appended to `runtime_results.csv`, finished (method, size) pairs are skipped on re-run, failed runs are not recorded. `summary`: Markdown table and `runtime_scaling.png`. Tested on 3,000 synthetic reads (the three methods run end to end). Note: the C++ program also writes `sketches.txt` and `pairwise_results.txt`; that I/O is inside the measured time. |

Fix found on the real data (same batch): the original Python LexicHash crashes with `IndexError: index 0 is out of bounds for axis 0 with size 0` on any read shorter than k_min (16); reproduced with a 10-base read (reads of 20, 31 and 32 bases run). The ENA E. coli file contains such reads (the error-rate filter does not remove them). `run` now takes `--min-length` (default 32 = k_max, the length below which the C++ program skips a read anyway), so both programs see the same reads; `fasta_records` returns the lengths (about L100-L112) and `make_subset` draws only from reads of at least that length (about L115-L130). On the real data the file has 196,049 reads (paper: 144,238) and 126,923 remain after the 30 % error filter (paper: 113,378); fastq-filter's definition of the average error rate (mean of the per-base error probabilities) was checked in its source and equals ours, so the difference is in the data file, not the filter.
---

## Batch 6 - branch `fastq-support` (starts from `daligner-ground-truth`; resolve item 2, second part: input needed for the E. coli runtime benchmark)
The E. coli data set of the paper (SRR11434956) is distributed as FASTQ and the C++ program read only FASTA.

| File | Lines | Type | What / why |
|---|---|---|---|
| `mycode/lexic_hash.cpp` | L3 | EDIT | Comment on the zlib include: FASTA or FASTQ. |
| `mycode/lexic_hash.cpp` | L33-L126 (`read_fasta`, comment L33-L42) | EDIT | The reader detects the format from the first non-empty line ('>' = FASTA, '@' = FASTQ). FASTQ records are `@header`, one or more sequence lines, a `+` line, then quality lines; the quality lines are skipped by length (as many characters as the sequence had) because a quality string may start with `@` or `+`. Sequences are cleaned exactly as before (upper case, only A, C, G, T kept), every record keeps its index (an empty read stays in the numbering), the function name and the FASTA path are unchanged. CRLF line endings of the file are kept. |
| `tests/test_fastq_input.py` | L1-L140 | NEW FILE | 8 checks (plain, gzip, CRLF without final newline, quality lines starting with `@` or `+`, N/IUPAC/lower case, wrapped sequence, empty read, `+name` line); every FASTQ run is compared with the FASTA run on the same mask file. All pass; the same test fails on the binary of batch 5. |
| `tests/README.md` | end of file | ADD | Section "FASTQ input (batch 6)". |

Regression checks with the new binary: `tests/test_input_handling.py` (all pass) and `tests/equivalence_py_vs_cpp.py` on NCTC1080 with 100 masks (0 of 200,600 sketch cells differ, 1,003 pairs identical).
Not changed: `--method` is still ignored, reads shorter than max_k are still skipped by the C++ code, there is still no option for mask strategies.

---

## Batch 9 - branch `hpc-scripts` (starts from `ecoli-benchmark`, which contains `multi-nctc`; code for the work that needs the HPCE cluster)
Remaining work that needs more compute than the laptop: the scorer comparison on the 40 other NCTC data sets (item 11), the E. coli runtime benchmark with the Python MinHash baseline (item 2), and more seeds for the thin runs (P. falciparum 2 seeds, NCTC1080 reverse-complement 1 seed). Nothing was run on Aqua: the scripts were tested locally with a stand-in for `qsub` (`hpc/tests/test_hpc_scripts.sh`: command lines for torque and pbspro, dependencies, restart-safety, small end-to-end runs of the NCTC jobs (scorer and mask strategies) and of the E. coli jobs for all three methods, summaries, collection). Facts used from the HPCE getting-started page: PBS with `qsub` / `qstat -an` / `qdel`, no compute on the login node, scratch files of finished jobs are deleted after 7 days, avoid deep folders and spaces. Not known and therefore kept in one file (`hpc/site.env`): queue names, PBS flavour (`nodes=1:ppn=N` or `select=1:ncpus=N`), module names, cores per node, walltime limits.

| File | Lines | Type | What / why |
|---|---|---|---|
| `evaluation/scorer_ablation.py` | L67 | EDIT | The number of C++ threads is `min(8, os.cpu_count())`; on a cluster `os.cpu_count()` is the whole node, not the allocated cores. The environment variable `LH_N_CPU` (set by the job set-up) overrides it; without it nothing changes. |
| `evaluation/multi_dataset_eval.py` | L206-L207, L217-L218 | EDIT | New option `--run-only`: run the data sets but do not write the summary, so that many one-data-set jobs do not write the same summary files. |
| `evaluation/prepare_nctc.py` | L1-L45 | NEW FILE | Converts the 1-based 5-column ground truths of the Spectral Jaccard Similarity repository to the 0-based `i j a +` format and prints reads, mean length, GC and true pairs per data set. Used by the NCTC job (the mask and multi-scale runs need the converted file as well). |
| `evaluation/ecoli_runtime_benchmark.py` | L157-L212, L271-L275 | EDIT | New options `--results-csv` and `--tmp-dir`, so that one job per (method, size) writes its own result file and its own temporary files (several jobs share `filtered.fasta` but nothing else); a `host` column (node name) is added when a file is created (an existing file keeps its columns); `summary` also reads `<work-dir>/results/*.csv`. |
| `hpc/site.env` | L1-L34 | NEW FILE | All site settings; any variable already set in the environment wins. |
| `hpc/submit.sh` | L1-L50 | NEW FILE | Builds the `qsub` command (torque or pbspro resources, queue, whole-node request, dependency, 15-character job names), passes job variables through a file in `~/lh_logs`, `DRY_RUN=1` prints the command only. |
| `hpc/common.sh`, `hpc/lib.sh` | L1-L35, L1-L13 | NEW FILES | Job set-up: modules, virtual environment, scratch folder removed at the end, compile `mycode/lexic_hash.cpp` on the node (`-march=native`), `LH_N_CPU`; `lib.sh` has the test "is this result file already there". |
| `hpc/setup_env.sh` | L1-L37 | NEW FILE | One-time set-up on the login node: virtual environment with `hpc/requirements.txt`, sparse clone of the 41 NCTC data sets, compiler and zlib check, `quota`. |
| `hpc/job_nctc.sh`, `hpc/submit_nctc.sh`, `hpc/job_nctc_summary.sh` | L1-L32, L1-L42, L1-L8 | NEW FILES | One job per NCTC data set (scorer comparison; optionally mask strategies and multi-scale), submit script skips data sets with results, summary job. |
| `hpc/job_ecoli_prepare.sh`, `hpc/job_ecoli_run.sh`, `hpc/submit_ecoli.sh`, `hpc/job_ecoli_summary.sh` | L1-L15, L1-L14, L1-L45, L1-L5 | NEW FILES | Prepare job (download if missing, gzip check, filter), one job per (method, size) on a whole node and one CPU, started after the prepare job, finished runs skipped; summary job. |
| `hpc/job_cmd.sh`, `hpc/collect.sh` | L1-L9, L1-L14 | NEW FILES | Run any command in the prepared environment; pack the small result files (no FASTA) into one archive to copy home. |
| `hpc/README.md`, `hpc/requirements.txt` | L1-L104, L1-L8 | NEW FILES | Step by step instructions, ready-made commands for the extra seeds, limits. |
| `hpc/tests/test_hpc_scripts.sh`, `hpc/tests/fake_qsub.sh` | L1-L52, L1-L19 | NEW FILES | The local test and the stand-in for `qsub` (it runs the job script at once). Found and fixed in the test itself: `grep -q` after `tar tzf` fails under `set -o pipefail` because tar gets SIGPIPE. |

Checked separately: `multiscale_eval.py` with the options the job uses (`--fasta --gt --seeds --procs --out`) on a 100-read subset of NCTC129 (it writes `<out>.csv`, which is what the restart check looks for).

Follow-up after the first login on Aqua (2 Dec 2026), same branch: `module avail` and `quota` were read off the real system. Quotas: home 50 GB (limit 52 GB), scratch 500 GB at `~/scratch`. Modules found: `gcc13.3.0` (also 12.3.0, 13.1.0, 10.x), `anaconda3_2024.10` (python 3.12 with the scientific packages), `python385` (too old), several GROMACS builds for the molecular-dynamics project. Changes: `hpc/site.env` L14 default `MODULES="gcc13.3.0 anaconda3_2024.10"`; `hpc/setup_env.sh` L19 creates the virtual environment with `--system-site-packages` (reuses the anaconda packages, installs only what is missing, such as pyfastx); `hpc/common.sh` L32-L38 `build_binary` retries with the zlib headers of the python module if the plain build fails (tested with a simulated missing `zlib.h`). Still unknown: PBS flavour and queue names (`qstat -q`, `qsub --version`, `pbsnodes -a` to be run on the login node).
Second follow-up (clone speed from the login node was 20 KB/s): `hpc/setup_env.sh` L30 now clones the NCTC data only if `$SJS_DIR/filtered_fasta` does not exist (before: if `$SJS_DIR/.git` did not exist), so a folder copied from the laptop with `scp` is accepted. `hpc/README.md`: "No internet" route now also describes the compressed copy.
Third follow-up (PBS settings read off Aqua, 2 Dec 2026, first test job accepted and run): PBS Pro 19.2.5 (`qsub --version`), 64 nodes of 40 cores and about 190 GB (`pbsnodes -a`), queues `small8`, `small20`, `small40` are enabled and show no core or time limits in `\qstat -q`; `workq` is stopped; a test job `qsub -q small8 -l select=1:ncpus=2:mem=2gb -l walltime=00:05:00` ran on cn015 (exit 0). On the login shell `qstat` is an alias for `qstat -anu be22b004` (use `\qstat` for other options). Changes: `hpc/site.env` L9, L11, L13: default `PBS_FLAVOUR=pbspro` (before: torque), `NODE_CORES=40` (before: 16), new `PBS_QUEUE_MAP="8:small8 20:small20 40:small40"` (queue chosen from the number of cores asked for; `PBS_QUEUE` still forces one queue); `hpc/submit.sh` L33-L40 picks the queue from that map (whole-node jobs go to `small40`); `hpc/tests/test_hpc_scripts.sh` L14 (torque line now sets `PBS_FLAVOUR=torque PBS_QUEUE_MAP=" "`) and new checks L19-L24 for the automatic queue (8 cores: `small8`; whole node: `small40` with `place=excl`); `hpc/README.md` L17 (step 2 replaced: settings are already filled in, alias note). Walltime limits of the queues are still unknown (nothing is set in the queue definitions); the first real runs will show.
Fourth follow-up (first real job on Aqua, 2 Dec 2026): the NCTC1080 job (`2717959`, queue small20, node cn010) failed after 14 s with compile errors inside `/lfs/sware/gcc9.2.0/include/...` (`fenv.h`, `unique_ptr.h`). Cause (from `module list` and `env` on the login node): every shell on Aqua, batch jobs included, starts with 11 modules already loaded (abaqus2018, amber11, ansys2020r1, comsol5.4, gromacs2019.6, mathematica11.2, matlab2018b, qe-6.6, intel2020, gcc920, cuda10.1); `CPATH` then contains `/lfs/sware/gcc9.2.0/include` and `which g++` is gcc 9.2.0, so after `module load gcc13.3.0` the gcc 13 compiler still read the gcc 9 headers (the `-I`-like effect of `CPATH`). `~/.bashrc` is empty, so the modules come from the system start-up files. Fix: new function `load_modules` in `hpc/lib.sh` L15-L26 (module purge, unset CPATH / C_INCLUDE_PATH / CPLUS_INCLUDE_PATH / LIBRARY_PATH, then load `$MODULES`; does nothing when `MODULES` is blank); `hpc/common.sh` L9-L11 (the old 4-line module block replaced by a call), `hpc/setup_env.sh` L5-L10 (same, now also sources `lib.sh`). Tested locally with a stand-in `module` command (calls in the right order, leftover CPATH removed) and `hpc/tests/test_hpc_scripts.sh` (all checks still pass). Not yet tested on Aqua.
Fifth follow-up (second real job on Aqua, 2 Dec 2026, job `2717964`): the build now worked (`module purge` fix), but the C++ program stopped at start: `libstdc++.so.6: version GLIBCXX_3.4.32 not found`, because the anaconda module puts its older `libstdc++` first in `LD_LIBRARY_PATH` and the program was built by gcc 13. The job still ended with `Exit_status = 0` and printed `done`, because `multi_dataset_eval.py` prints the error of a failed C++ run and continues. Changes: `hpc/common.sh` L27-L47 (`build_binary`: `-static-libstdc++ -static-libgcc`, gcc library folder written into the program as RPATH with `-Wl,--disable-new-dtags` so it comes before `LD_LIBRARY_PATH`, the same flags in the zlib fallback build, the log line lists the libraries the program will load, and the job stops with an error if one is missing); `hpc/job_nctc.sh` L31-L32 (after every evaluation the result file must exist, else the job exits with status 1, so a failed run can no longer look finished). Tested locally (build with the new flags: no libstdc++ in `ldd`, RPATH set; `hpc/tests/test_hpc_scripts.sh` with a real build in the job). Not yet tested on Aqua.
Sixth follow-up (full NCTC submission on Aqua, 2 Dec 2026): after 20 jobs `qsub` answered `would exceed per-user limit on resource smallq in complex`, and `submit_nctc.sh` stopped with an error (the other 21 data sets were not submitted). The first real job (`2717971`, NCTC1080, 1 seed) had run correctly (2 min 31 s, result files written). Change: `hpc/submit_nctc.sh` L33-L54: the per-user limit is no longer an error, the script says "queue limit reached: run this same command again" and exits normally; the job id of every submitted data set is kept in `~/lh_logs/nctc_jobs/<name>.id` and a data set whose job is still queued or running (`qstat <id>` succeeds) is not submitted twice; the summary line also counts "already queued or running". `hpc/tests/test_hpc_scripts.sh` L59-L75 (check 7, with stand-ins for `qsub` and `qstat`). Because the 20 jobs submitted before this change have no id files, wait until they have finished before running the command again.

## Batch 10 - results of the full NCTC run on Aqua (branch `hpc-scripts`; resolve item 11, multi-data-set check)
All 41 data sets were run on Aqua on 2 Dec 2026 (500 masks, seeds 1-3, no reverse complements, theta >= 0.2). Files added (new, no existing file changed except this log): `evaluation/results/nctc41_aqua/README.md` (settings and headline), `multi_dataset_summary.md`, `multi_dataset_long.csv`, `multi_dataset_auprc.png`, `runs/*.csv` (41 raw and 41 summary files). Result: mean AUPRC all pairs 0.799 -> 0.941 with exp-decay(0.1, top 100) (+0.142, 95 % CI +0.121 to +0.166, better on 41/41), mean of top 100 0.939 (+0.140); pipeline pool (alpha 5) 0.776 -> 0.899 (+0.123, CI +0.106 to +0.142) and 0.914 for mean of top 100 (+0.139, CI +0.120 to +0.159); AUROC changes by at most 0.003. Same picture as the 8-data-set laptop pilot (+0.143 / +0.126). Not yet done for item 11: the sentence in the paper that says how the settings were chosen (the exp-decay settings were first examined on NCTC1080), and the reverse-complement setting on the other data sets.
Seventh follow-up (E. coli set-up on Aqua, 2 Dec 2026): from the Aqua login node the ENA server did not answer (`curl`: connection timed out, no proxy variable set), so the FASTQ is downloaded on the Mac and copied with `scp`. Changes: `hpc/submit_ecoli.sh` L21-L34 (job ids kept in `~/lh_logs/ecoli_jobs/`, a prepare job that is still queued is reused instead of submitting a second one), L35-L59 (whole-node runs ask for 180 GB memory, `ECOLI_EXCL_MEM`; a run whose job is still queued or running is skipped; a per-user limit from `qsub` stops the script quietly with a message instead of an error); `hpc/tests/test_hpc_scripts.sh` L77-L85 (check 8: limit, no double submission, memory request); `hpc/README.md` (section B: download route and the limit). Cluster facts found on the way: the queues `small8/small20/small40` are routed by the server (a job sent to small8 with 8 cores was run in small20), at most about 20 jobs per user, nodes have 40 cores and about 190 GB.


## Batch 11 - extra scorer runs from Aqua (branch `hpc-scripts`; resolve item 11 and the thin-seed points of the P. falciparum and NCTC1080 runs)
Three jobs (`pf_8seeds`, `pf_500masks`, `n1080_rc`, PBS ids 2718101-2718103, 8 cores, 17-20 minutes each, exit status 0, empty error logs) were run on Aqua on 2 Dec 2026 with `evaluation/scorer_ablation.py`, and the six result files were copied to `evaluation/results/aqua_extra/` (new folder, nothing existing changed except this log): `scorer_ablation_Pfalciparum_8seeds{,_summary}.csv` (200 masks, seeds 1-8, alpha 2/5/10, three reverse-complement settings), `scorer_ablation_Pfalciparum_500masks{,_summary}.csv` (500 masks, seeds 1-3; the mask number is taken from the job name), `scorer_ablation_NCTC1080_rc5{,_summary}.csv` (500 masks, seeds 1-5, all pairs and alpha 5, three settings), and `README.md` (table and reading). Result, pipeline alpha 5, mean AUPRC max-y -> exp-decay(0.1, top 100): P. falciparum 200 masks no_rc 0.069 -> 0.220, rc_fwd_rows_only 0.105 -> 0.238, rc_strand_aware 0.109 -> 0.351 (better in 8 of 8 seeds in all nine pool/setting rows); 500 masks 0.079 -> 0.266, 0.114 -> 0.282, 0.116 -> 0.374 (3 of 3); mean of top 100 gives the same size of gain. NCTC1080 (5 seeds) no_rc 0.825 -> 0.915 (all pairs 0.846 -> 0.948), better in 5 of 5. AUROC differs by at most 0.002 between the scorers. The gain is therefore also seen on a second organism with mixed strands and with 8 seeds instead of 2. Reverse complements: on P. falciparum `rc_strand_aware` is clearly best (AUROC 0.650 -> 0.712, exp-decay AUPRC 0.220 -> 0.351, alpha 5, 200 masks) and `rc_fwd_rows_only` (what `refine_match_pairs()` did before the batch 3 strand fix; it now scores like `rc_strand_aware`) gets only part of it (0.238); on NCTC1080 (single strand) turning them on lowers all numbers (exp-decay pipeline 0.915 -> 0.671 -> 0.467), as the docstring of the script already says. Open for item 11: the sentence in the paper that says the exp-decay setting was first examined on NCTC1080; the P. falciparum run is a second data set but its parameters were not fixed beforehand either (the code default decay 0.1/top 100 is used in the table, the best grid point is 0.004-0.034 AUPRC higher). Not yet done: the E. coli runtime benchmark (the FASTQ is being copied to Aqua, item 2).

## Batch 12 - strand composition of the data sets and the reverse-complement figure (branch `hpc-scripts`)
Question: which of the 41 NCTC data sets have reverse-strand true pairs? The ground truths of the Spectral Jaccard Similarity repository have 5 columns without a strand, and `evaluation/multi_dataset_eval.py` L48-L58 (`convert_gt`) writes '+' on every line, so the earlier remark "all ground-truth lines are '+'" for NCTC1080 carried no information about the reads. New files (nothing existing changed except the three text edits below): `evaluation/strand_composition.py` (estimates the strand of every true pair from shared 20-mers with the read and with the reverse complement of the other read; a call needs at least twice as many shared k-mers on one strand and at least 10; a plain "more on one strand" rule was wrong for 11 % of the P. falciparum pairs because AT-rich low-complexity reads share k-mers with their own reverse complement, found by comparing with its real labels), `evaluation/results/strand_composition.csv`, `evaluation/plot_rc_analysis.py`, `evaluation/results/rc_analysis.{png,svg}`, `evaluation/results/rc_analysis_table.md`. Check on P. falciparum (3,000 of 3,175 true pairs): 1,767 pairs decided, 99.4 % agree with the labels, 41 % undecided; opposite-strand share 47.5 % estimated against 48.2 % in the labels (1,529 of 3,175). Result: all 41 NCTC data sets have at most 1.5 % opposite-strand pairs (largest NCTC4672 1.5 %, NCTC4136 1.0 %, NCTC5047 0.9 %; pooled 0.3 % of the decided pairs, 3.9 % undecided). The reverse-complement settings can therefore only be judged on P. falciparum so far, and the 41-data-set run without reverse complements was the right setting for those data. Text edits: `evaluation/scorer_ablation.py` L26-L28 (the NCTC1080 remark now says the '+' lines carry no information and cites the new estimate), `evaluation/README.md` (new section "Reverse-complement analysis"), `evaluation/results/aqua_extra/README.md` (NCTC1080 line). Still open: a second mixed-strand data set (for example newer long reads) to test the reverse-complement settings.

## Batch 13 - MinHash accuracy baseline (branch `hpc-scripts`; needed for the paper: until now no MinHash accuracy was computed anywhere in this repository, MinHash only appeared as the runtime baseline of the E. coli benchmark)
New files: `evaluation/minhash_baseline.py`, `evaluation/minhash_summary.py`, `tests/test_minhash_sketch.py`. The original Python MinHash needs about 6.4e9 Python-level hash calls for one 1,000-read data set (500 functions x 12.8 kb x 1,003 reads), so the script keeps the original pairing and scoring code (`MinHash.pairwise_comparison`: pair returned when more than `min_n_col` = 1 hash functions collide, score (l1 + l2) * c / (H + c)) and replaces only the sketching with a vectorised version (hash `(a * 2-bit k-mer code + b) mod 1073741827`, a and b uniform below 2^30, as in `random_hash_func`, but on the collision-free 2-bit code instead of Python's `hash()` of the string; k <= 24). Test: sketch equals the definition (plain loop), the share of equal entries estimates the Jaccard similarity of the k-mer sets (0.487 against 0.499, standard error 0.025), reverse-complement sketch, and the original pairing returns the overlapping pair only. Cluster: `hpc/lib.sh` L11 (`nctc_eval_done` knows `minhash`, file `~/lh_results/minhash_nctc/<data set>.csv`), `hpc/job_nctc.sh` L10 (folder) and the new `minhash)` branch of the evaluation loop (k values from `MH_KS`, default `10 12 14 16 20`), `hpc/submit_nctc.sh` L3 and `hpc/README.md` L45 (option text), `hpc/tests/test_hpc_scripts.sh` new check 2b (job on NCTC1080 with k = 14, one seed, 50 hash functions, and the summary; all tests pass). Preliminary result, NCTC1080, seed 1, pool top 5n (the size of `pipeline_a5`): MinHash AUPRC 0.768 (k = 10), 0.938 (12), 0.936 (14), 0.908 (16), 0.773 (20); LexicHash 0.825 (max-y), 0.916 (exp-decay 0.1/top 100), 0.932 (mean of top 100). A well-chosen k therefore gives MinHash the accuracy of the new scorers on this data set and the original max-y LexicHash is below it; a badly chosen k costs 0.15-0.17 AUPRC. Consequence for the paper: claim "no k to choose and a better score than the original", not "better than the best MinHash", unless the 41-data-set run shows more. To run: `bash hpc/submit_nctc.sh --evals minhash` on Aqua, then `minhash_summary.py`.

## Batch 14 - leave-one-data-set-out choice of the scorer parameters (branch `hpc-scripts`; answers "was the parameter setting tuned on the data it is scored on?", resolve item 11)
New files: `evaluation/loo_parameter_selection.py`, `evaluation/results/nctc41_aqua/loo_parameter_selection.md` and `.csv`; `evaluation/README.md` (new section). Input: the raw files `evaluation/results/nctc41_aqua/runs/*.csv` (all scorers and the whole grid: exp-decay with 8 decays x 5 top-k, mean of the top k, count of masks with y >= t, likelihood-style sum; 3 seeds averaged per data set). For each data set the candidate with the best mean AUPRC on the other 40 is applied to it. Result, pool `pipeline_a5`, mean AUPRC over the 41 held-out data sets: max-y 0.776; code default (decay 0.1, top 100) 0.899 (+0.123, 95 % interval +0.106 to +0.142); leave-one-out choice 0.914 (+0.138, +0.119 to +0.158, better than max-y on 41 of 41); best fixed on all 41 (in-sample) also 0.914; best per data set (oracle) 0.915. Pool `all_pairs`: 0.799, 0.941, 0.954 (+0.155, +0.132 to +0.181), oracle 0.954. The same candidate is chosen in all 41 rounds (pipeline: decay 0.01, top 100, or mean of the top 100 when all families are allowed; all pairs: decay 0.01, top 50), so there is no selection effect: the leave-one-out score equals the in-sample score. Two findings for the paper: (1) the code default decay 0.1 is 0.013-0.015 AUPRC below the best grid point; (2) the best grid points sit at the smallest decay (0.01), where the weights are almost flat, and the plain mean of the top 100 match lengths is as good (0.914); the exponential weighting itself adds nothing over a mean of the top k. Not changed: the default in `LexicHash.py` (changing it would change what all earlier tables mean); decision for the authors: report "mean of the top-k match lengths" as the method, or move the default to decay 0.01.

## Batch 15 - simulated reads for the reverse-complement claim (branch `hpc-scripts`; resolve item 11, scope of the reverse-complement result)
Reason: all 41 NCTC data sets are single-strand (batch 12), so the reverse-complement settings were judged on P. falciparum alone. What the original paper does (Section 3.1): it adds the reverse-complement reads D-bar to every data set and sketches D and D-bar together; the code (`LexicHash.py` L341) labels a pair '-' when one read is from D and the other from D-bar. It reports no run with and without reverse complements, and does not say how strand is handled in its DALIGNER/minimap2 ground truth. Other tools: Mash uses canonical k-mers (strand-free, `-n` keeps strand), diBELLA 2D uses canonical k-mers, mapquik tracks the relative strand of a match; MashMap3, minimap2 and the strobemer papers evaluate on PBSIM-simulated reads or on truth from a reference mapping. So simulated reads with exact truth are the usual route.
New files (no existing file changed except `hpc/site.env`, `hpc/README.md`, `evaluation/README.md`, `hpc/tests/test_hpc_scripts.sh` and this log):
| File | Lines | Kind | What and why |
|---|---|---|---|
| `evaluation/simulate_reads.py` | L1-L212 | NEW FILE | Runs PBSIM3 (`--strategy wgs`, ERRHMM-SEQUEL model or a real-read sample), parses the MAF files (reference start, span, read strand), writes mixed reads, ground truth `i j a strand` from positions, a single-strand control (same reads, '-' reads reverse-complemented back, same indices) and a truth summary. `a = o * mean(l/span)` so that `load_true_pairs` reproduces the reference-coordinate theta. |
| `evaluation/summarize_sim_rc.py` | L1-L101 | NEW FILE | Mean AUPRC per pool, data type, rc setting and scorer over the simulated data sets; paired effect of the rc settings. |
| `tests/test_simulate_reads.py` | L1-L110 | NEW FILE | Pair arithmetic on hand-made reads, truth file and loader, and (with `PBSIM`, `PBSIM_DATA`) a real run: forward copy equals reverse-complemented minus reads, labelled strand matches the read's 12-mers for 80 reads, about half the reads on each strand. PASS. |
| `hpc/job_simulate.sh`, `hpc/submit_simulate.sh`, `hpc/build_pbsim.sh` | L1-L37, L1-L51, L1-L18 | NEW FILES | One job per (genome, simulation seed); restart-safe; PBSIM3 compiled from one source file with `g++` (its configure step fails here). |
| `hpc/site.env` | L25-L28, L36 | EDIT | `SIM_GENOME_DIR`, `PBSIM_SRC`, `PBSIM`, `PBSIM_DATA`, `WALL_SIM`. |
| `hpc/tests/test_hpc_scripts.sh` | L45-L59 | EDIT | New check 2c (skipped without `PBSIM`, `PBSIM_DATA`): a simulated job on a 120 kb random genome, restart skip, summary. All hpc tests pass. |
| `hpc/README.md`, `evaluation/README.md` | new section D / new section | EDIT | Commands and description. |
| `evaluation/results/sim_rc_selftest/` | 4 files | NEW | Self-test only. |
Self-test (random 1.5 Mb genome, 493 reads, 49.9 % minus strand, 1,259 true pairs of which 49.4 % opposite-strand; 3 scorer seeds, 500 masks, alpha 5): the strand labels agree 100 % (1,257 pairs checked) with the k-mer estimate of `strand_composition.py` (decided pairs); `rc_strand_aware` gives identical AUPRC on the mixed reads and on the single-strand copy (0.845 pipeline, 0.879 all pairs for exp-decay), as it must. Pipeline AUPRC (max-y / exp-decay) on the mixed reads: no_rc 0.366 / 0.425, rc_fwd_rows_only 0.604 / 0.668, rc_strand_aware 0.743 / 0.845; on the single-strand copy: 0.711 / 0.817, 0.740 / 0.843, 0.743 / 0.845. NOT a result for the paper: a random genome has no repeats or low-complexity regions, which is where reverse complements add chance matches on real genomes (NCTC1080). To do: real reference genomes (download on the Mac, copy to `~/sim_genomes`), 3 simulation seeds each.

## Batch 16 - E. coli results so far and the C++ thread-scaling runs (branch `hpc-scripts`; resolve item 2)
Measured on Aqua (whole node, 1 CPU per run, 100 masks, alpha 5, same shuffled subsets), CPU-min / peak MB: C++ 10k 6.66 / 322, 30k 20.05 / 897, 50k 33.27 / 1,677, 70k 46.51 / 2,056, 90k 59.91 / 3,103, 113,378 75.59 / 3,919, 126,620 84.41 / 4,444; Python LexicHash 10k 7.33 / 492, 30k 23.43 / 1,090, 50k 36.87 / 1,685 (larger sizes still running). Findings: C++ time is linear (40.0 CPU-s per 1,000 reads from 10k to 127k); C++ is only 1.10-1.17 times faster than Python on one CPU (my earlier "1.3-1.5 times" came from other data and does not apply here); C++ memory is about linear, 30-35 MB per 1,000 reads (an earlier remark here and in chat that it grows faster than the read count was wrong, it came from three points); the paper's 515.7 MB for 113,378 reads cannot be compared with these numbers, because the Python run already needs 492 MB at 10,000 reads (different measurement, probably). Compare C++, Python and MinHash only with each other.
Code (the C++ program already takes `--n_cpu`; the benchmark always passed 1):
| File | Lines | Kind | What and why |
|---|---|---|---|
| `evaluation/ecoli_runtime_benchmark.py` | docstring, `is_threaded` + `command` (L143-L159), method check in `run` (L165-L167), thread table in `summary` | EDIT | Method `cpp_tN` = C++ with `--n_cpu N`. `summary` keeps these runs out of the one-CPU table and plot and lists them separately: wall time, speed-up and efficiency against the 1-thread `cpp` run of the same size, CPU time, peak memory. |
| `hpc/submit_ecoli.sh` | method `case` | EDIT | Accepts `cpp_tN` (whole node, name `ec_cppt8_126923`). |
| `hpc/job_ecoli_run.sh` | L2 | EDIT | Comment only. |
| `hpc/tests/test_hpc_scripts.sh` | check after the E. coli runs, plus one summary check | EDIT | `cpp_t2` run and the thread-scaling table. All hpc tests pass. |
| `hpc/README.md` | part B | EDIT | The command. |
To run: `bash hpc/submit_ecoli.sh --methods "cpp_t4 cpp_t8 cpp_t16 cpp_t40" --sizes 126923 --skip-prepare`. These runs measure wall time scaling, not the one-CPU comparison, so they must not be mixed into the CPU-time table of the paper.

## Batch 17 - E. coli runtime benchmark complete for C++ and Python LexicHash, parallel runs of the Python package (branch `hpc-scripts`; resolve item 2)
Results (copied to `evaluation/results/ecoli_runtime/`): CPU-min, one CPU. Python / C++: 10k 7.3 / 6.7, 30k 23.4 / 20.1, 50k 36.9 / 33.3, 70k 51.9 / 46.5, 90k 70.2 / 59.9, 113,378 89.0 / 75.6, 126,620 98.1 / 84.4, so C++ is 10-18 % faster on one CPU. Peak memory (MB), Python / C++: 70k 2,349 / 2,056, 90k 3,107 / 3,103, 113,378 4,064 / 3,919, 126,620 4,565 / 4,444: about the same (C++ 0-13 % lower). Our Python run takes 89.0 CPU-min at 113,378 reads against the paper's 100.1 on its own hardware (same order, so the set-up reproduces). C++ thread scaling at 126,620 reads, wall-min (speed-up, efficiency): 1 thread 84.8, 4 threads 23.3 (3.64, 0.91), 8 threads 12.2 (6.97, 0.87), 16 threads 6.3 (13.45, 0.84), 40 threads 3.1 (27.5, 0.69); CPU time grows 9 % (84.4 to 91.6 min) and memory falls 10 % at 40 threads.
Correction to what I said while the runs were queued: the original Python package is parallel as well (`multiprocessing.Pool` with `--n_cpu` in `sketching` and `prefix_tree_multiproc`, `LexicHash.py` L99 and L263), so the 27.5-fold C++ speed-up must not be reported as "C++ is 32 times faster than Python on 40 CPUs" (98.2 / 3.1). The fair comparison needs the Python package at the same number of processes.
| File | Lines | Kind | What and why |
|---|---|---|---|
| `evaluation/ecoli_runtime_benchmark.py` | `thread_method`, `is_threaded`, `command` (L145-L169), thread table in `summary` | EDIT | Method `py_lexichash_tN` (Python package with `--n_cpu N`) next to `cpp_tN`; the scaling table has a method column and takes the 1-CPU run of the same family as baseline. |
| `hpc/submit_ecoli.sh`, `hpc/job_ecoli_run.sh`, `hpc/README.md` | method `case`, comment, part B | EDIT | Submit and document `py_lexichash_tN` (job name `ec_pylht8_126923`, 10 h limit, whole node). |
| `hpc/tests/test_hpc_scripts.sh` | checks after the E. coli runs | EDIT | `py_lexichash_t2` run and the table title. All hpc tests pass. |
| `evaluation/results/ecoli_runtime/` | 2 files | NEW | The table above and its set-up. |
To run on Aqua: `bash hpc/submit_ecoli.sh --methods "py_lexichash_t4 py_lexichash_t8 py_lexichash_t16 py_lexichash_t40" --sizes 126923 --skip-prepare`. Python starts a worker with a copy of the sketches for each process, so memory may be several times the 4.6 GB of one process at 40 processes; the job has 180 GB.

## Batch 18 - MinHash against LexicHash on all 41 NCTC data sets, and the Python-versus-C++ scaling table (branch `hpc-scripts`; resolve items 2 and 11)
No code changed. New data: `evaluation/results/minhash_nctc41/` (`runs/` = the 41 per-data-set files of `minhash_baseline.py`, `minhash_vs_lexichash.md` and `.csv` from `evaluation/minhash_summary.py`); `evaluation/results/ecoli_runtime/runtime_summary.md` replaced by the full table (with `py_lexichash_tN`), plus `runtime_scaling.png`; `evaluation/results/ecoli_runtime/README.md` L7-L8 (what has been run; the 90,000-read C++ wall time of 71.7 min against 59.9 CPU-min, probably a busy node, is not to be used).
Accuracy (mean AUPRC over 41 sets, no reverse complements, 500 hash functions, pool of 5n pairs): LexicHash max-y 0.776, exp-decay (0.1, top 100) 0.899, mean of top 100 0.914; MinHash k=10 0.738, k=12 0.920, k=14 0.919, k=16 0.882, k=20 0.725. Paired AUPRC difference (LexicHash minus MinHash, bootstrap 95 % interval over data sets): original max-y minus MinHash k=12 -0.145 (-0.180 to -0.112), better on 1 of 41; exp-decay minus k=12 -0.022 (-0.041 to -0.002), better on 14; mean of top 100 minus k=12 -0.006 (-0.026 to +0.014), better on 23, minus k=14 -0.005 (-0.021 to +0.011), better on 25, minus k=16 +0.033 (+0.014 to +0.052), better on 33. The best single k is 12 (best on 23 sets) or 14 (18 sets); a per-data-set oracle k reaches 0.925 and k=12 loses 0.005 against it.
Reading: with a well chosen k, MinHash is as accurate as the new LexicHash scorers and clearly better than the original max-y. The claim the data support is "the new scoring removes the original method's gap to MinHash and needs no choice of k" (k=10 and 20 lose 0.19-0.20 of AUPRC to the oracle, k=16 loses 0.04). The claim "more accurate than MinHash" is not supported. The mean of the top 100 gives MinHash's accuracy without a k chosen from the ground truth, but the real k in practice would be chosen without it, so this advantage is untested here.
Runtime (E. coli, 126,620 reads, wall-min, speed-up, efficiency): C++ 1 / 4 / 8 / 16 / 40 threads: 84.8 / 23.3 / 12.2 / 6.3 / 3.1 (27.5x, 0.69); Python package with 1 / 4 / 8 / 16 / 40 processes: 98.2 / 24.4 / 12.8 / 6.7 / 2.7 (35.8x, 0.90). So on one node the Python package is as fast as or faster than C++ at 40 processes, with the same peak memory (about 4.6 GB against 4.0 GB). The C++ version is only 10-18 % faster on one CPU. A speed claim for the C++ rewrite is not supported by these runs.

## Batch 19 - repository tidy-up and merge into `main`
Before the merge `main` (7ca1c58, pull request #8) lacked 15 commits of `hpc-scripts`; `multi-nctc`, `ecoli-benchmark`, `daligner-ground-truth`, `fastq-support` and `resolve-batch1` to `resolve-batch4` had no commit that `main` did not already contain, so `hpc-scripts` was the only branch left to merge. No conflicts. Changes:
| File | Lines | Kind | What and why |
|---|---|---|---|
| `.gitignore` | L1-L16 | NEW FILE | Ignores `__pycache__/`, `*.py[cod]`, virtual environments, macOS and editor files, object files, compiled `lexichash_b*` and `*.tar.gz` result archives (the small result tables under `evaluation/results` stay tracked). |
| 38 `*.pyc` files | removed from the index only | UNTRACKED | In `LexicHash-main`, `LexicHash_1`, `LexicHash_1orig`, `experiment with lexichash`, `evaluation/__pycache__` and `tests/__pycache__`. Files on disk are unchanged. |
Not done (not asked): the duplicate copies `LexicHash_1`, `LexicHash_1orig`, `experiment with lexichash`, `LexicHash-main` are still in the repository, and the licence of the upstream code has not been checked. Tests after the merge, all pass: the 11 scripts in `tests/` (two need `--cpp-bin`) and `hpc/tests/test_hpc_scripts.sh` (the real PBSIM run is skipped without `PBSIM`, `PBSIM_DATA`).

## Batch 20 - learned pair scorer (logistic regression, gradient boosting, neural network) and secondary metrics (branch `classifier`; resolve item 11, optional extension)
Correction to what I said when proposing this: the existing result files hold only summary metrics, not the per-pair match lengths, so they could not be reused; the 500 match lengths of every candidate pair were regenerated from the reads (C++ program, mask seed 1, 41 data sets).
| File | Lines | Kind | What and why |
|---|---|---|---|
| `evaluation/lh_eval.py` | L126-L189 | ADD | `load_theta`, `theta_array`, `secondary_metrics`: the first report's Spearman / Pearson and top-k metrics, kept as secondary metrics. The correlation uses only true pairs with score > 0 (ground-truth theta exists only there) and returns the number of pairs used; the top-k overlap breaks ties at random and averages over 10 orders (the old `test.py` counts depended on the line order of the file). No existing function changed. |
| `tests/test_secondary_metrics.py` | L1-L40 | NEW FILE | Monotone score gives Spearman 1 and overlap 1, reversed order gives -1, unscored pairs are left out, a constant score gives NaN and an overlap of 0.2 (the chance level) whatever the pair order, `load_theta` formula. PASS. |
| `evaluation/pair_classifier.py` | L1-L182 | NEW FILE | `features` and `loo` as described in `evaluation/README.md`. 25 features of the match lengths (values at ranks 1-500, means of the top 10/50/100/all, exp-decay 0.1 and 0.01, counts of masks with y >= 14...32) plus the two read lengths. |
| `evaluation/results/pair_classifier/` | `loo.md`, `loo_long.csv` | NEW | Result below. |
| `evaluation/README.md` | L124-L131 | ADD | New section. |
Result (41 NCTC data sets, pool = alpha 5 candidates, evaluated over all pairs, mean AUPRC): max-y 0.776, exp-decay (0.1, 100) 0.900, mean of the top 100 0.916; logistic regression 0.924, gradient boosting 0.924, MLP 0.925 (with or without read lengths, 0.924-0.925). Paired difference to the mean of the top 100: +0.008 to +0.009, 95 % interval +0.007 to +0.011, better on 40 or 41 of 41 data sets; to max-y: +0.147 to +0.148. AUROC does not move (0.969). Spearman against ground-truth theta: 0.173 (max-y), 0.357 (exp-decay), 0.488 (mean of top 100), 0.54-0.57 (learned); top-1000 overlap: 0.328, 0.463, 0.528, 0.538-0.558.
Reading: a learned scorer adds a small but consistent +0.009 AUPRC over the mean of the top 100, and the three model families give the same number, so about 0.925 looks like the ceiling of what the 500 match lengths of a pair can say; the read lengths add about 0.001. The mean of the top 100 gets 0.916 of it with no training. For the paper: report the fixed score as the method and the classifier as an upper bound, not as a new method. Pearson of the learned scores (0.33-0.34) is below the mean of the top 100 (0.416) because the classifier outputs probabilities that saturate near 0 and 1; Spearman is the fair correlation here.
Limits: one mask seed; one pool (alpha 5); the classifiers are trained on labels from the same kind of ground truth (DALIGNER, theta >= 0.2) as the test; no reverse complements; hyper-parameters not tuned. A pixel or image representation of the sketches was not tried: the 500 masks have no order, so the order-free summary used here is the natural input (see the chat of 3 Dec).
Learning curve (added the same day; `pair_classifier.py curve`, `evaluation/results/pair_classifier/lc_curve.md` and `.csv`): the 12 fixed held-out data sets, trained on m of the other 29 (3 random draws each). Mean AUPRC on the 12: mean of the top 100 0.900, max-y 0.741; logistic regression 0.907 (m = 2), 0.908 (5), 0.908 (10), 0.908 (20), 0.908 (29); gradient boosting 0.906 (2), 0.907 (5), 0.908 (10), 0.908 (20), 0.908 (29); std over draws 0.0000-0.0015. The curve is flat from two training data sets on, so more NCTC training data would not raise the +0.008 over the mean of the top 100. More training data could still matter for other read types (PacBio HiFi, ONT), which can be simulated with PBSIM3 models of those platforms; that is untested.
Calibration across data sets (`pair_classifier.py calibration`, `evaluation/results/pair_classifier/cal_calibration.md` and `.csv`; logistic regression on match lengths and read lengths, leave-one-data-set-out, 41 data sets): mean predicted probability against the observed share of true pairs in the alpha 5 pool 0.609 against 0.609 (per data set the mean absolute gap is 0.023, expected calibration error 0.029, Brier 0.056); the pooled reliability table runs from 0.032 predicted / 0.021 observed in the lowest bin to 0.987 / 0.984 in the highest, with the middle bins under-predicting by 0.02-0.06. Keeping pairs with p >= 0.5: precision 0.942 (per data set 0.886-0.978), recall of all true pairs 0.872 (0.688-0.945), 3,037 pairs kept on average (1,730-4,035; the number adapts to the data set, whereas alpha fixes it at 5n). Recall is capped by the pool: the alpha 5 pool holds on average 0.938 of the true pairs (minimum 0.708). Smaller pools made by keeping the 2n and 1n candidates with the longest maximum match (an emulation of alpha 2 and 1, not a rerun): share of true pairs 0.840 and 0.864 against a mean predicted 0.831 and 0.856.
Correction to my own statement of 3 Dec ("probabilities do not transfer between pool sizes"): that worry is not supported for pools chosen by the match lengths themselves. The model gives P(true | match lengths), and a pool that is a function of the match lengths does not change it, so the probabilities stay calibrated when alpha changes. What remains untested: other read types and error rates, coverage far from these data sets, and the real alpha 1 and alpha 2 runs of the C++ program (the emulation takes the top candidates by maximum match with random ties, which the prefix-tree order only approximates).

## Batch 21 - script that builds evaluation sets from real HiFi / Nanopore reads (branch `real-reads`, stacked on `classifier`; extension for the reverse-complement and read-type claims)
Why: the 41 NCTC sets are all Sequel CLR reads and almost all single-strand, and the PBSIM sets are simulated, so no claim about HiFi or Nanopore reads, or about reverse complements in real data other than *P. falciparum*, rests on real reads yet.
| File | Lines | Kind | What and why |
|---|---|---|---|
| `evaluation/prepare_long_reads.py` | L1-L291 | NEW FILE | Maps reads (FASTA/FASTQ/.gz or unaligned BAM through `pysam`) to a reference with `mappy` (presets `map-hifi`, `map-ont`, `map-pb`), keeps uniquely mapped reads, cuts `--n-windows` windows from the largest contig, thins reads starting in a window to `--depth`, and writes `NAME_reads.fasta`, `NAME.txt` (truth, 0-based `i j a strand`), the single-strand `_fwd` pair of files, `_reads.tsv` and `_summary.json`. The truth reuses `true_pairs` and `write_truth` of `simulate_reads.py`, so the formula is the one of the simulated sets. Only positions are kept during mapping and the selected reads are read a second time, so memory stays small for a 500 MB BAM. |
| `tests/test_prepare_long_reads.py` | L1-L169 | NEW FILE | 1,500 reads of 3-7 kb with 3 % substitutions, 2 % insertions and 3 % deletions on random strands from a random 120 kb genome; the position-based truth and the script's truth agree (Jaccard 0.998 in both windows, 607 against 608 and 588 against 587 pairs); the strand column agrees on all shared pairs; `_fwd` flips exactly the `-` reads; BAM input gives the same reads as FASTA input. PASS. The output also goes through `pair_classifier.py features` (C++ program) without change. |
| `evaluation/README.md` | L133-L140 | ADD | New section. |
Decisions to know about: (1) reads that map to two places, or whose best hit covers under 80 % of the read, are dropped, which also removes reads that cross the origin of the circular chromosome and chimeras; (2) the truth comes from mapping, not from read-to-read alignment, so it is as good as the reference and the mapping (about 1 % error in the coordinates; only pairs within a few tens of bp of theta = 0.2 can flip); (3) `--depth` (default 10) sets how many true partners a read has (about 1.3 x depth), the NCTC sets are lower-coverage than that, so run it at two depths before comparing to the NCTC numbers; (4) the data sets are windows of one genome, so they are not independent: treat the windows of one run as repeats, not as extra data sets.
Data (to be downloaded by the user; the sandbox cannot reach these hosts): PacBio HiFi `m64004_210929_143746.bc2008.bam` (471.9 MB) of the 2021-11-Microbial-96plex set (barcodes bc2008, bc2032, bc2056, bc2080 are *E. coli* K-12 MG1655; the README of the set gives ccs v6.2.0 and lima v2.3.99); Nanopore `Loman_E.coli_MAP006-1_2D_50x.fasta` (255.2 MB, Zenodo record 1172816, md5 aee5bb69b8b6bc0b6e2f2e33a86d437c; the same record has `E.coli_PacBio_40x.fasta`, 212.2 MB, md5 75ff144f...). Reference: `~/sim_genomes/ecoli_k12.fna` (NC_000913.3).

## Batch 22 - equal-budget multi-scale test on the 41 NCTC data sets (branch `multiscale-equal-budget`, stacked on `real-reads`; resolve item 10)
Why: the earlier multi-scale test (Batch 4, NCTC1080 only) compared 2,300 masks against 500, so its +0.011 could be "more masks". Here every configuration uses exactly 500 masks.
| File | Lines | Kind | What and why |
|---|---|---|---|
| `evaluation/multiscale_equal_budget.py` | L1-L225 | NEW FILE | `run`: C++ program once per data set and mask seed (500 masks, scale 32, alpha 5), y of all pairs, then 12 configurations as functions of y (each group of masks capped at its scale K); `summary`: tables with paired differences and bootstrap intervals over data sets. Pools: `all_pairs` (pairs with max y >= 14, the program's `min_k`, are scored) and `pipeline_a5` (the C++ alpha 5 candidates). |
| `evaluation/multiscale_k64_check.py` | L1-L93 | NEW FILE | Same comparison for scale 64 with the Python sketches of `multiscale_eval.py` (the C++ program stops at 32), all pairs scored, 8 data sets, 2 seeds. |
| `tests/test_multiscale_equal_budget.py` | L1-L50 | NEW FILE | Every configuration has 500 masks; capping, the per-mask division by K, the three scorers on a hand-made y. PASS. |
| `evaluation/results/multiscale_equal_budget/` | `runs/` (41 files), `equal_budget_summary.md`, `equal_budget_per_dataset.csv`, `k64_check/`, `k64_check_summary.md` | NEW | Results below. |
| `evaluation/README.md` | L142-L148 | ADD | New section. |
Check that justifies the method: the sketch of scale K equals the first K bases of the scale-32 sketch of the same mask. On NCTC1080 (C++ runs with `--max_k 16` and `24` and the first K positions of the same 500 masks, 1,243,009 mask-pair values) k=24 was identical in all values and k=16 in 99.993 % (the rest are substrings at read ends). The k=16 sketches are stored right-aligned (shift left by 2(32-K) bits before comparing).
Result (mean AUPRC over 41 data sets and 3 seeds; alpha 5 pool, all-pairs in brackets):
| configuration | exp-decay (0.1, top 100) | mean of top 100 | max y |
|---|---|---|---|
| single scale 32 | 0.899 (0.937) | 0.914 (0.952) | 0.776 (0.798) |
| single scale 24 | 0.905 | 0.916 | 0.739 |
| single scale 20 | 0.909 | 0.916 | 0.697 |
| single scale 16 | 0.914 (0.956) | 0.917 (0.955) | 0.600 (0.541) |
| best mix, 100 masks at 32 + 400 at 16 | 0.913 (0.953) | 0.916 (0.951) | 0.752 |
| 250 at 32 + 250 at 16 | 0.908 (0.945) | 0.907 | 0.776 |
| 125 at each of 32, 24, 20, 16 | 0.906 (0.943) | 0.910 | 0.775 |
Paired differences (95 % bootstrap interval over data sets). Single scale 16 against single scale 32 (alpha 5 pool): exp-decay +0.0152 (+0.0132 to +0.0173), better on 41 of 41; mean of top 100 +0.0032 (+0.0028 to +0.0037), 41 of 41; max y -0.175. Every mix against single scale 16 with the same ranking rule: negative, between -0.0008 (100 at 32 + 400 at 16, mean of the capped lengths, better on 1 of 41) and -0.0205 in the alpha 5 pool (-0.0485 in all pairs), better on at most 5 of 41 data sets in any row (both pools). Mixes against single scale 32 with the exp-decay score are positive (+0.0023 to +0.0137; 400 at 32 + 100 at 16 is -0.0017), but the same gain comes from lowering the scale alone.
Scale above 32 (8 data sets, all pairs scored, Python sketches): 500 masks at scale 64 against scale 32: exp-decay -0.0020 (better on 4 of 8), mean of top 100 +0.0028 (7 of 8), max y +0.0152 (8 of 8); the mix 250 at 64 + 250 at 32 is worse than scale 32 (exp-decay -0.0129, mean of top 100 -0.0533, 0 of 8). On average 26 % of the true pairs (14-37 % by data set) have a mask matching more than 32 bases, so long matches exist, but they add no ranking power beyond the capped lengths.
Reading: on the NCTC reads (Sequel CLR, about 85 % accuracy), at equal budget no mix of scales beats the best single scale; a single lower scale (16 to 20 bases) is as good or better than the mixes and than scale 32, mostly because the capped lengths carry less noise from the long, chance-dependent matches. The earlier gain of the multi-scale pipeline came from the extra masks (Batch 4), and its max-of-lengths merge is the worst way to combine them (max y at scale 16 is 0.60 because the cap creates ties). For the paper: do not claim a multi-scale gain for this read type; report a single scale, and the finding that a scale of 16 raises AUPRC over 32 by 0.003 (mean of the top 100) to 0.015 (exp-decay) on this read type. The mean of the top 100 changes by only 0.003, so scale 32 stays an acceptable default.
Limits: (1) the alpha 5 pool comes from the scale-32 prefix tree for every configuration, so a real scale-16 run would find a different pool; "all pairs" removes this but scores only pairs with max y >= 14 (1.2 % of true pairs lost on average, up to 4.5 % in one data set); (2) only CLR reads: the claim that multi-scale helps was made for data with longer, more accurate matches (HiFi) and is untested; the real-read script of Batch 21 is meant for that; (3) mask seeds 1-3, one scorer decay (0.1) and top 100; (4) the scale-64 part has 8 data sets and 2 seeds; (5) scales are compared by capping, so a scale-16 run with `min_k` 13 also differs from the truncation at read ends only (99.993 %).

## Batch 23 - reverse-complement test on simulated reads, 4 genomes x 3 seeds (branch `sim-rc-results`, stacked on `multiscale-equal-budget`; data only, no code change)
Why: the claim that strand-aware reverse complements are needed rested on *P. falciparum* alone. PBSIM3 (error-HMM, depth 3, mean read length 12 kb, about 1,100 reads per set) gives data with exact truth and about half of the true pairs on opposite strands (50.4 %; 48.2 to 52.0 % by set).
| File | Lines | Kind | What |
|---|---|---|---|
| `evaluation/results/sim_rc/sim_rc_summary.md` | all | NEW | Output of `summarize_sim_rc.py` on 12 sets (*B. subtilis* 168, *E. coli* K-12, *P. aeruginosa* PAO1, *S. aureus* NCTC 8325; seeds 1-3). |
| `evaluation/results/sim_rc/sim_rc_summary_long.csv` | all | NEW | One row per set, pool, data, setting, scorer. |
| `evaluation/results/sim_rc/per_set/` | 36 files | NEW | Per-set `*_mixed_summary.csv`, `*_fwd_summary.csv`, `*_truth_summary.json`. |
| `evaluation/README.md` | L149-L151 | ADD | Short section. |
Not included: ground truth, reads and per-run CSVs (large; they stay in the Aqua archive `lh_results_20261204_0218.tar.gz`).
Result, mean AUPRC (alpha 5 pool; scorer = mean of the top 100 in brackets after exp-decay): reads as sequenced (both strands): no reverse complements 0.361 (0.347), scoring the forward rows only 0.531 (0.547), strand-aware 0.744 (0.770). The same reads turned to one strand: 0.726 (0.717), 0.752 (0.751), 0.744 (0.770). Strand-aware minus no reverse complements on mixed-strand reads: exp-decay +0.383 (95 % bootstrap interval +0.376 to +0.390), mean of the top 100 +0.422 (+0.415 to +0.430), max y +0.323 (+0.312 to +0.333), better on 12 of 12 sets in every row; all pairs: +0.415, +0.482, +0.329. By genome (mean of top 100, mixed strands, alpha 5): no reverse complements 0.316-0.368, strand-aware 0.738-0.800.
Checks: (1) with strand-aware scoring the mixed and the single-strand copy give the same AUPRC (largest difference over all sets, pools and scorers 2.8e-6), so the score does not depend on the strand a read was written in; (2) the mixed-strand sets lose 0.37 AUPRC (exp-decay) without reverse complements, which is the size of the effect expected when half of the true pairs are on opposite strands.
Not an effect of strand alone: on the single-strand copy strand-aware scoring is slightly better than no reverse complements (exp-decay +0.018, +0.008 to +0.028; mean of the top 100 +0.053, +0.043 to +0.062; max y +0.006, interval includes 0). Strand-aware scoring takes, per mask, the larger y of two row pairs, so it sees up to twice as many match lengths. Do not present that gain as strand detection.
Read lengths and error model: PBSIM3 errhmm model with default settings of `hpc/job_simulate.sh`; absolute AUPRC (0.74-0.80) is below the NCTC values (about 0.9) because depth 3 leaves each read with about 2 true partners; compare settings within this table, not across tables.
Open: the three *P. falciparum* simulations (jobs 2718750-2718752, 12-hour limit, queued 02:04 on 4 Dec) are not in these numbers; the 4-hour jobs of 3 Dec were killed (`PBS: job killed: walltime 14473 exceeded limit 14400`). The real-read evidence for reverse complements is still the *P. falciparum* run of Batch 3.


## Batch 24 - merge of batches 20 to 23 into `main` (4 Dec 2026)
`log-alpha-check` had already been merged on GitHub (PR #9). Merged locally and pushed: `log-alpha-check`, then `sim-rc-results`, which contains `classifier` (Batch 20), `real-reads` (Batch 21), `multiscale-equal-budget` (Batch 22) and `sim-rc-results` (Batch 23), then `origin/main`. No conflicts. All 14 test scripts pass (the two that need the C++ program were run with the prebuilt binary). Branches are left in place on GitHub.

## Batch 25 - mask base orders: 4 cyclic against all 24 (branch `mask-permutations`, from `main`; experiment, default unchanged)
Why: each mask position allows only 4 of the 24 orders of the four bases (rank of base b = (b - m) mod 4). Question: do arbitrary orders give better sketches? Also tests the end-of-read padding, which uses m ^ 3 (the last-ranked base only for m = 0 and 2).
| File | Lines | Kind | What |
|---|---|---|---|
| `mycode/lexic_hash.cpp` | L131-L156 | ADD | `perm_mode`, tables `PERM_ORDER` / `PERM_RANK` of the 24 orders (same order as `std::next_permutation`), `preferred_base`, `base_rank`, `pad_base`. Cyclic mode returns exactly the old values (including padding m ^ 3). |
| `mycode/lexic_hash.cpp` | L180-L262 | EDIT | `load_masks` also reads a permutation file (4 digits per position, most preferred base first; a file must not mix formats; each group must be an order of 0-3); `save_masks` writes the format in use. |
| `mycode/lexic_hash.cpp` | L326, L329, L381, L416 | EDIT | Candidate search uses `preferred_base`, tie-break uses `base_rank`, padding uses `pad_base` (was `mask[j]`, `(b - mask[j] + 4) % 4`, `mask[i] ^ 3`). |
| `mycode/lexic_hash.cpp` | L868 | ADD | `init_perm_tables()` at the start of `main`. |
| `tests/test_mask_permutations.py` | L1-L197 | NEW FILE | 15 checks: valid tables; cyclic files give the same sketches and pairs as a binary built from `main` (with and without rc); C++ sketches equal a brute-force Python reference (every start position, ties to the first) for cyclic masks, the same orders in permutation format and random 24-order masks, with short reads so that padding is used (about 800 of 2,400 values); the two cyclic forms differ only where padding is used; malformed files are refused. PASS. Also PASS with the new binary: `test_input_handling.py`, `test_fastq_input.py`, `equivalence_py_vs_cpp.py` (NCTC1080, 20 masks: identical). |
| `evaluation/mask_permutations.py` | L1-L226 | NEW FILE | `run`: arms `cyclic` (numpy RandomState(seed), 0-3), `cyclic_permfmt` (same orders as permutations: only padding differs), `perm24` (RandomState(10000 + seed), 0-23); 500 masks, max_k 32, min_k 14, alpha 5, no rc; AUPRC of maxy, exp-decay (0.1, top 100), mean of top 100 in the alpha 5 pool and all pairs with max y >= 14 (functions of `multiscale_equal_budget.py`); match-length histograms of all true pairs and of false pairs among 20,000 random pairs. Resumable. `summary`: differences against the cyclic arm on the same seeds, bootstrap over data sets. |
| `evaluation/mask_permutations_complexity.py` | L1-L64 | NEW FILE | Low-complexity share of the chosen substrings (longest run, distinct 2-mers, base shares) for both arms. |
| `evaluation/results/mask_permutations/` | `runs/`, `hist/` (41 files each), `mask_permutations_summary.md`, `per_dataset.csv`, `match_length_hist.csv`, `complexity_check.txt` | NEW | Results below. |
| `evaluation/README.md` | L152-L155 | ADD | New section. |
Runs: 41 NCTC sets; `cyclic` and `perm24` seeds 1-3, `cyclic_permfmt` seed 1 (287 C++ runs, about 30 s each; the run was stopped once by the 2-hour limit of the sandbox and resumed, no partial rows).
Result (mean AUPRC; alpha 5 pool, all pairs in brackets): cyclic maxy 0.776 (0.799), exp-decay 0.899 (0.939), mean of top 100 0.914 (0.953); 24 orders 0.773 (0.796), 0.898 (0.938), 0.914 (0.953). Differences, 24 orders minus cyclic, same seeds (95 % bootstrap interval over data sets): mean of top 100 -0.0005 (-0.0024 to +0.0014; better on 17 of 41), all pairs -0.0001 (-0.0007 to +0.0005); exp-decay -0.0011 (-0.0032 to +0.0010), all pairs -0.0009 (-0.0021 to +0.0001); max y -0.0034 (-0.0067 to +0.0001; better on 11 of 41), all pairs -0.0033 (-0.0061 to -0.0004). Padding only (seed 1): 0.0000 in every row (largest difference in any data set 2.1e-4, max y). Checks: the numbers above were recomputed from `runs/` independently of `summary`; the cyclic arm (new numpy masks) reproduces the single-scale-32 baseline of Batch 22 (0.899, 0.776, 0.914).
Match lengths: 24 orders raise the gap between mean y of true and false pairs by +0.0092 (+0.0078 to +0.0104; larger on 40 of 41 sets), from 0.676 to 0.684, and the share of true-pair values with y >= 14 from 3.15 % to 3.20 %. The chosen substrings are slightly less often low-complexity (longest run >= 6: 7.7 % to 7.3 % on NCTC1080, 4.9 % to 4.6 % on NCTC92 and NCTC3046), and such substrings give true pairs a lower mean y (6.82 against 6.90 on NCTC1080). The shift is too small to change ranking.
Caution: seed 1 alone showed a gain (mean of top 100 +0.0032, exp-decay +0.0026); seeds 2 and 3 showed -0.0019 and -0.0028. The seed-to-seed standard deviation of AUPRC per data set is 0.006 for the same arm, so one seed cannot detect differences of this size.
Reading: arbitrary base orders give no AUPRC gain over the cyclic orders, and the padding value does not matter on these reads. For the paper: one sentence that the cyclic orders lose nothing against all 24 orders (difference -0.0005, interval -0.0024 to +0.0014). Keep the default cyclic masks; the permutation format stays available for experiments.
Limits: CLR reads only; mask seeds 1-3; the complexity check uses 3 data sets and seed 1.

## Batch 26 - simulated reads with both strands: P. falciparum (branch `sim-rc-pfalciparum`, from `main`)
Why: the batch 23 simulations covered 4 bacteria; P. falciparum 3D7 (23.3 Mb, AT-rich) was killed twice at the queue walltime at depth 3 (4 h, then 12 h). Rerun on Aqua at depth 1 (`bash hpc/submit_simulate.sh --depth 1 --walltime 12:00:00`, jobs 2718916-2718918), all 3 finished; archive `lh_results_20261205_1846.tar.gz`. The 12 bacterial result files in the archive are byte-identical to batch 23.
| File | Lines | Kind | What |
|---|---|---|---|
| `evaluation/compare_sim_genomes.py` | L1-L77 | NEW FILE | Compares genome groups from the per-seed result files: AUPRC (maxy, exp-decay 0.1/top 100, mean of top 100) for mixed strands with strand-aware rc, per pool, and the share of true pairs that reach each pool (recall_scored). |
| `evaluation/results/sim_rc_pfalciparum/` | `per_set/` (15 files), `sim_rc_pfalciparum_summary.md`, `sim_rc_pfalciparum_summary_long.csv`, `genomes_compared.md` | NEW | P. falciparum results (`summarize_sim_rc.py`) and the comparison with the bacteria. |
| `evaluation/results/sim_rc/per_set/` | 24 files `*_s[123]_mixed.csv`, `*_s[123]_fwd.csv` | ADD | Per-seed result files of the 12 bacterial sets (batch 23 kept only the summaries); needed by `compare_sim_genomes.py`. |
| `evaluation/README.md` | L151-L154 | ADD | New section. |
Data: 3 simulations, 1,889-1,907 reads (mean length about 12.3 kb), 1,150-1,207 true pairs (theta >= 0.2), 51.3 % of them on opposite strands. Depth 1, so about 0.6 true pairs per read (bacteria at depth 3: about 1,100 reads and more true pairs per read); genome and depth are confounded.
Result 1, reverse complements (mixed strands, strand-aware minus no rc, 3 of 3 sets each): alpha 5 pool exp-decay +0.196, mean of top 100 +0.213, max y +0.041; all pairs +0.375, +0.435, +0.048. Strand-aware results on the mixed and the single-strand copy agree exactly on all pairs and within 0.0003 in the alpha 5 pool (same true pairs in the pool; differences at the pool cut-off).
Result 2, genomes (mixed strands, strand-aware; mean over sets and mask seeds, range in brackets):
| | alpha 5 pool: max y | exp-decay | mean of top 100 | all pairs: max y | exp-decay | mean of top 100 |
|---|---|---|---|---|---|---|
| 4 bacteria (12 sets) | 0.600 | 0.744 | 0.770 | 0.609 | 0.798 | 0.762 |
| P. falciparum (3 sets) | 0.072 (0.036-0.112) | 0.400 (0.334-0.474) | 0.419 (0.349-0.491) | 0.082 (0.047-0.120) | 0.634 (0.603-0.676) | 0.660 (0.631-0.694) |
The original score nearly fails on P. falciparum (0.08), while exp-decay and mean of top 100 reach 0.63-0.66 on all pairs: about 8 times the original. The alpha 5 pool holds only 46.4 % of true pairs (bacteria 86.3 %), so it caps the pipeline: 0.42 against 0.66 when all pairs are scored.
Reading: (1) strand-aware scoring is needed on this genome too; (2) the new scores matter most where the original one fails; (3) for AT-rich or repetitive genomes the candidate pool (5 per read) is the bottleneck, a point for Limitations. Depth 1 against 3 is a confound; a depth-1 bacterial run would separate it (not done).

## Batch 27 - mask-count sweep, 100 to 1000 nested masks (branch `mask-count-sweep`, from `main`)
Why: the original paper's experiments use 100 masks, the code default is 500. Does the gain of the new scores hold at fewer masks, and where does adding masks stop helping?
| File | Lines | Kind | What |
|---|---|---|---|
| `evaluation/mask_count_sweep.py` | L1-L270 | NEW FILE | `run`: one C++ run per set and seed with 1000 cyclic masks (numpy RandomState(seed); its first 500 rows are batch 25's cyclic masks); scores the first 100, 250, 500, 750, 1000 masks (nested) on all pairs with max y >= 14 over those masks; scorers maxy, expdecay and mean100 (fixed top 100) and expdecay_top20 / mean_top20 (top 20 % of the masks, so 100 masks are not averaged over every mask). `timing`: C++ runs with the first n masks (alpha 5, 2 CPUs, seed 1) on 4 sets, wall time, peak memory, alpha 5 pool AUPRC (C++ needs its output folder created: L143). `summary`: means, paired differences, seed spread, split by GC content and by AUPRC at 500 masks. |
| `evaluation/results/mask_count_sweep/` | `runs/` (41 files), `per_dataset.csv`, `gc_content.csv`, `timing.csv`, `mask_count_summary.md` | NEW | Results below. |
| `evaluation/README.md` | L151-L154 | ADD | New section. |
Runs: 41 NCTC sets x seeds 1-3 (123 runs of about 55 s), then 4 sets (NCTC1080, NCTC92, NCTC3046, NCTC74) x 5 counts for timing. Check: the 500-mask point reproduces batch 25's cyclic arm exactly (all pairs: 0.7991, 0.9386, 0.9527; NCTC1080 16,780 pairs kept).
Result (mean AUPRC, all pairs with max y >= 14; 100 / 250 / 500 / 750 / 1000 masks):
- max y (original): 0.704 / 0.783 / 0.799 / 0.798 / 0.795. Best at 500; 1000 minus 500 -0.0037 (-0.0076 to +0.0000).
- exp-decay: 0.816 / 0.917 / 0.939 / 0.941 / 0.940. Flat after 500 (1000 minus 500 +0.0014, -0.0003 to +0.0033).
- mean of top 100: 0.782 / 0.912 / 0.953 / 0.961 / 0.965. Still rising (1000 minus 500 +0.0125, +0.0103 to +0.0148, all 41 sets); top 20 % version 0.820 / 0.925 / 0.953 / 0.959 / 0.962 (+0.0091 from 500 to 1000).
- At 100 masks, the paper's setting: exp-decay minus max y +0.112 (0.816 against 0.704), mean of top 20 % minus max y +0.116. The new scores beat the original at every count.
- 100 to 500 masks: +0.095 (max y), +0.123 (exp-decay), +0.171 (mean of top 100), better on 41 of 41 sets each.
- Seed-to-seed standard deviation of AUPRC per set falls with more masks: mean of top 100 0.0092 (100) to 0.0021 (500) to 0.0012 (1000); max y 0.0134 to 0.0090 to 0.0068.
- Groups (mean of top 100): gain from 100 to 500 masks is larger for sets with higher GC (+0.200 against +0.142; Spearman 0.47, p 0.002) and for sets with lower AUPRC at 500 (+0.204 against +0.136; Spearman -0.73, p 6e-8). GC and AUPRC at 500 are not correlated (Spearman -0.14, p 0.39). GC of the reads ranges 0.331-0.565.
- Cost (C++, 2 CPUs, about 1,000 reads): wall time 5.1 / 12.3 / 24.0 / 36.6 / 48.9 s, linear in the mask count; peak memory 28 / 32 / 42 / 52 / 62 MB. Alpha 5 pool: true pairs in the pool 84.4 % / 93.8 % / 96.9 % / 97.6 % / 97.9 %; AUPRC mean of top 100 0.788 / 0.914 / 0.952 / 0.960 / 0.963 (4 sets).
Reading: 500 masks is a reasonable default. The original score and exp-decay stop improving at 500; mean of top 100 gains about +0.01 more at 1000 for twice the run time. The improvement of the new scores over the original holds at the paper's 100 masks (+0.11). Sets that are harder at 500 masks gain most from more masks.
Limits: nested masks from one 1000-mask draw per seed; CLR reads of about 1,000 reads per set; timing on 4 sets, one machine (2 CPUs); the alpha 5 pool depends on the count and was measured only in the timing runs.

## Batch 28 - merge of batches 25 and 27 into `main` (5 Dec 2026)
Batch 26 was already in `main` (pull request #10). Merged `mask-permutations` (batch 25) and `mask-count-sweep` (batch 27) with `--no-ff`. Conflicts only in the appended files `RESOLVE_LOG.md` and `evaluation/README.md`; resolved by keeping every section, in batch order 25, 26, 27. After the merge the README sections sit at L153-L156 (batch 25), L157-L159 (batch 26) and L160-L162 (batch 27); the README line numbers written in those batch entries refer to their branches.
Checks on the merged code: C++ rebuilt; `test_mask_permutations.py` (against the binary built from the previous `main`), `test_input_handling.py`, `test_fastq_input.py` and the other 10 tests in `tests/` all pass.

## Batch 29 - real HiFi and Nanopore reads (branch `real-reads-eval`, from `main`)
Why: every earlier result used NCTC CLR reads or simulations. Data (downloaded and prepared on the Mac, `prepare_long_reads.py`, batch 21): PacBio HiFi `m64004_210929_143746.bc2008.bam` (14,604 reads, 14,538 unique and usable) and Loman Nanopore `Loman_E.coli_MAP006-1_2D_50x.fasta` (md5 aee5bb69b8b6bc0b6e2f2e33a86d437c; 25,452 reads mapped, 23,821 usable), mapped to NCBI GCF_000005845.2 (E. coli K-12 MG1655). 3 windows per read type: 988-1,029 HiFi reads (mean length about 9.0 kb), 1,019-1,038 Nanopore reads (about 9.8 kb); 6,346-7,218 true pairs (theta >= 0.2), about 13 true partners per read, 49.6 % of true pairs on opposite strands.
| File | Lines | Kind | What |
|---|---|---|---|
| `evaluation/compare_sim_genomes.py` | L2, L24, L50 | EDIT | Reads any `*_mixed.csv` / `*_fwd.csv` (was `*_s<seed>_...`, simulations only) so real-read sets are included; docstring and title name read-set groups. Output for batch 26 unchanged below the title (checked with diff). |
| `evaluation/scorer_across_data.py` | L1-L47 | NEW FILE | Mean AUPRC of 7 scorers on NCTC (no rc), HiFi, Nanopore, simulated bacteria and P. falciparum (mixed strands, strand-aware), both pools. |
| `evaluation/saturation_check.py` | L1-L76 | NEW FILE | Share of pairs whose max y reaches 32, masks with y = 32, mean of the 100 largest y; for true, weak-overlap (0 < theta < 0.2) and no-overlap pairs. |
| `evaluation/results/real_reads/` | `hifi/`, `ont/` (per-seed CSVs, summaries, truth summaries, read tables), `real_hifi_summary.md`, `real_ont_summary.md` (+ `_long.csv`), `read_types_compared.md`, `scorers_across_data.md`, `saturation_check.md` | NEW | Results below. |
| `evaluation/README.md` | L163-L164 | ADD | New section. |
Runs: 12 `scorer_ablation.py` runs (6 sets x as sequenced / forward copy), C++ built from `main` after batch 28, about 9 min each.
Result 1, reverse complements (as sequenced, strand-aware minus no rc, 3 of 3 sets each): all pairs: HiFi exp-decay +0.282, mean of top 100 +0.283; Nanopore +0.427, +0.445. Alpha 5 pool: HiFi +0.103, Nanopore +0.113. Strand-aware results on the two copies agree exactly on all pairs and within 0.0014 (HiFi) and 0.0002 (Nanopore) in the alpha 5 pool.
Result 2, scores (as sequenced, strand-aware, all pairs; mean AUPRC): HiFi max y 0.469, exp-decay 0.1/top 100 0.790, mean of top 100 0.791, exp-decay 0.02/all masks 0.992, count of y >= 14 0.992; Nanopore 0.670, 0.912, 0.941, 0.935, 0.946.
Result 3, saturation (`saturation_check.md`, one set each): on HiFi every true pair and every weak-overlap pair has max y = 32 (true pairs 217 of 500 masks at 32, top-100 mean 31.9), so max y cannot rank them and the top-100 scores are near their cap; Nanopore 87 % of true pairs reach 32; NCTC1080 36 %. Scores that use all masks keep ranking accurate reads.
Result 4, across data types (`scorers_across_data.md`, all pairs): exp-decay 0.02 over all masks: NCTC 0.950 (default 0.941), HiFi 0.992 (0.790), Nanopore 0.935 (0.912; mean of top 100 0.941), simulated bacteria 0.790 (0.798), simulated P. falciparum 0.689 (0.634). It is the best or within 0.011 of the best of these seven scorers on every type. Caution: picked after looking at these results; HiFi and Nanopore have 3 sets each; no intervals.
Result 5, pool: the alpha 5 pool keeps 65.3 % (HiFi) and 58.5 % (Nanopore) of true pairs, because these sets have about 6.5 true pairs per read and alpha 5 keeps 5 pairs per read; alpha 5 pool AUPRC is therefore capped (HiFi 0.59-0.66, Nanopore 0.57-0.58). At this depth alpha must be larger.
Reading: (1) strand-aware scoring is needed on real reads too; (2) on accurate (HiFi) reads the original score fails through saturation at 32, and top-100 scores lose about 0.2 AUPRC against scores over all masks; (3) a candidate default robust across read types is exp-decay 0.02 over all masks, to be confirmed on held-out data; (4) alpha should follow coverage.
Limits: E. coli only; 3 windows per read type from one run each; one reference; truth from mapping (unique reads only).

## Batch 30 - merge of batch 29, and set-up of the next runs (branch `next-runs`, merged into `main`, 7 Dec 2026)
Merged `real-reads-eval` (batch 29) into `main` without conflicts. Then prepared three runs: simulations at depth 1 (separates read depth from genome for P. falciparum), candidate pools at alpha 10 and 20 (the alpha 5 pool held 46-65 % of true pairs in batches 26 and 29), and held-out real-read sets to test exp-decay 0.02 over all masks, which batch 29 picked after seeing its results.
| File | Lines | Kind | What |
|---|---|---|---|
| `hpc/submit_simulate.sh` | L5, L12, L26, L38, L43 | EDIT | `--out-dir NAME` (default `sim_rc`): results subfolder, passed to the job as `SIM_OUT` and used by the skip check. |
| `hpc/job_simulate.sh` | L5, L13 | EDIT | Writes to `$RESULTS_DIR/${SIM_OUT:-sim_rc}`. |
| `hpc/job_real.sh` | L1-L29 | NEW FILE | One real-read set: `scorer_ablation.py` on the reads as sequenced and the forward copy (alphas default 5 10 20), copies the results, truth summary and read table to `$RESULTS_DIR/${REAL_OUT:-real_reads}`; skips finished sets. |
| `hpc/submit_real.sh` | L1-L41 | NEW FILE | One job per set in `--sets-dir` (`--only`, `--seeds`, `--alphas`, `--n-hash`, `--cpus`, `--walltime`, `--out-dir`, `--force`; DRY_RUN=1). |
| `hpc/tests/test_real_and_outdir.sh` | L1-L55 | NEW FILE | Fake-qsub test: a real set cut to 150 reads scored with 30 masks and alphas 5, 10; restart skip; `--only`; missing `--sets-dir`; `--out-dir` reaches the job and the skip check, the default folder is unaffected. ALL PASS (with HiFi set w1). |
| `evaluation/prepare_long_reads.py` | L114-L116, L129, L199-L202, L251-L261, L263, L282-L284 | EDIT | `--offset F` shifts the window centres by F of their spacing; `--exclude-reads TSV ...` drops reads used by earlier sets; both recorded in the summary JSON (`window_offset`, `excluded_reads`, `exclude_files`). |
| `tests/test_prepare_long_reads.py` | L155-L178, L189 | ADD | Held-out test: excluded count reported, no shared reads, offset and moved window recorded. ALL PASS. |
| `evaluation/compare_sim_genomes.py` | L50-L51, L60-L63, L72-L76 | EDIT | Reports every alpha pool present (sorted by alpha), not only alpha 5; output for batch 26 unchanged (checked with diff). |
| `evaluation/heldout_check.py` | L1-L75 | NEW FILE | Comparison fixed before the held-out results: candidate (exp-decay 0.02, all masks) minus default (exp-decay 0.1, top 100), AUPRC, mixed strands, strand-aware, all pairs, per set; secondary: each alpha pool and candidate minus mean of top 100. On the batch 29 sets it reproduces the batch 29 numbers (HiFi +0.202, Nanopore +0.023 over the default; Nanopore -0.006 against mean of top 100). |
| `hpc/README.md` | L112-L128 | ADD | Sections E (depth 1 and pools) and F (real-read sets). |
Note on the held-out windows: with about 1,000 reads at depth 10 a window is about 0.9 Mb wide, and the free stretches between the three default windows of the 4.6 Mb genome are about 0.65 Mb, so windows at offset 0.5 overlap the earlier ones by about 0.1-0.6 Mb of genome; the reads themselves are all new (`--exclude-reads`).

## Batch 31 - experiments from the seed papers (branch `seed-paper-experiments`, from `main`, 7 Dec 2026)
Why: strobemer, minmer, strobealign and SubseqHash papers suggest weaknesses that LexicHash could have (error type, homopolymers, no tolerance for edits inside the matched prefix). Plan and decision rules were committed before any result (`evaluation/PLAN_batch31.md`, commit 9c8c069).
| File | Lines | Kind | What |
|---|---|---|---|
| `evaluation/PLAN_batch31.md` | L1-L69 | NEW FILE | Questions E1-E5, predictions H1-H3, decision rules, limits of the design. |
| `evaluation/error_model.py` | L1-L108 | NEW FILE | iid errors with total rate, substitution share and homopolymer share; rate bookkeeping used by the simulators. |
| `evaluation/pair_error_curves.py` | L1-L189 | NEW FILE | E1: related and unrelated random pairs, share of masks with y >= 14, effective error from the decay of P(y >= l), TPR at fixed FPR; `run` and `summary`. |
| `evaluation/simulate_error_grid.py`, `evaluation/make_error_grid.py` | L1-L130, L1-L79 | NEW FILE | Read simulation on an error grid (designs e2, e3, e4), with truth files; seeds share read positions across homopolymer shares. |
| `evaluation/reduce_reads.py`, `evaluation/reduction_study.py` | L1-L61, L1-L148 | NEW FILE | E3: raw, hpc and cap2 reads, scored with truth from the original reads; gain tables against raw. |
| `evaluation/tolerant_match.py` | L1-L144 | NEW FILE | E4: decode the sketch bases, y_tol = prefix + longest substitution, insertion or deletion run (counted if the run is at least 0, 4 or 8 bases), scored on all pairs and on the alpha 5 pool. |
| `evaluation/scorer_ablation.py` | L196-L219, L222, L243-L245, L250, L252-L253, L297 | EDIT | `operating_points` (precision at 80 % recall, recall at 90 % precision, cut-offs only between tied blocks), the two columns in every summary, `--truth-fasta`. Existing columns unchanged. |
| `tests/test_error_model.py`, `test_error_grid_sim.py`, `test_operating_points.py`, `test_tolerant_match.py`, `hpc/tests/test_batch31.sh` | whole files | NEW FILE | All PASS. |
| `hpc/job_batch31.sh`, `hpc/submit_batch31.sh`, `hpc/README.md` | L1-L73, L1-L80, L129-L151 and L163 | NEW FILE / ADD / EDIT | Cluster tasks e1, e2, e3sim, e3nctc, e3real, e4nctc, e4sim; DRY_RUN=1. |
| `evaluation/results/batch31/` | - | NEW | Summaries and per-set summary CSVs only (no FASTA). |
| `evaluation/README.md` | L166-L167 | ADD | New section. |
Runs (sandbox, 1 thread, 500 masks, C++ from `main` after batch 28): E1 3 mask seeds, 2,000 bp, errors 2-20 % (plus 400 bp, errors 15-30 %, added after seeing that the TPR criterion saturated, so post-hoc); E2 9 simulated sets, mask seed 1; E3 10 NCTC sets (seed 1) and 9 simulated sets (q = 0, 0.5, 0.8, seed 1); E4 4 simulated sets, mask seeds 1 and 2.
Result H1 (error type): at the pair level the share of masks with y >= 14 is a little lower for substitutions than for indels (15 %: 0.088 indel only, 0.064 substitution only), but the effective per-base error from the decay is the same (0.146 against 0.150), and the TPR at FPR 1e-4 is 1.000 everywhere up to 20 % error, so E1 cannot separate the error types at 2,000 bp. At 400 bp and 30 % error the TPR at FPR 1e-3 is 0.961 for indels and 0.725 for substitutions (post-hoc). At read level (E2, default scorer, all pairs) the AUPRC gap, indel only minus substitution only, is -0.001 at 5 %, +0.009 at 10 % and +0.094 at 15 % (0.911 against 0.817); for exp-decay 0.02 over all masks the gap at 15 % is 0.255. So the direction is the opposite of the gate (the gate asked for indel-only lower by 0.05 or 0.03): substitutions are the harder error. The strict invariance prediction fails at 15 % and holds at 5 and 10 %. The randstrobe gate stays closed and E5 was not run.
Result H2 (homopolymers, default scorer, all pairs): hpc minus raw AUPRC is -0.0089 at q = 0, +0.0071 at q = 0.5, +0.0173 at q = 0.8 (3 of 3 seeds, difference between q = 0.8 and q = 0 at least 0.01 in every seed); NCTC (10 sets) mean +0.0110 (range -0.0017 to +0.0311). cap2 is smaller (+0.0047 NCTC). H2 is supported for NCTC and simulations. Not tested: P. falciparum, ONT, HiFi (cluster tasks prepared).
Result H3 (edit-tolerant match, default scorer, all pairs, min run 8): +0.010 at 5 %, +0.037 (20 % substitutions) and +0.070 (substitution only) at 15 %; min run 0 gives +0.054 and +0.100, so the run threshold costs gain. On the alpha 5 pool (candidates still come from exact matches) the gain at 15 % is only +0.007 and +0.008. For count y >= 14 and exp-decay 0.02 over all masks the all-pairs gain at 15 % is +0.14 to +0.19, pool gain +0.01 to +0.05. The threshold (+0.005 at 15 %) is met on all pairs and on the pool, but the large gains need tolerant matching to find candidates, which this test does not do. NCTC E4 not run.
Deviations from the plan: E2 used mask seed 1 only; E3 NCTC seed 1 only; E1 400 bp variant added post hoc; one random genome without repeats; one mask draw per seed; simulated seeds share read positions across q.
Limits: simulated errors are iid; indel-substitution comparison depends on the same genome and depth; E4 uses sketch contents only, no new candidate generation.

## Batch 31, addendum - rebuilding a truncated real-read file (7 Dec 2026)
Why: after copying `real_reads_out` between the laptop and Aqua, `ecoli_ont_h_w1_reads.fasta` was cut off at 6,258,688 bytes (637 of 1,015 reads) on both machines; the other 11 sets have equal read counts in the as-sequenced and forward files.
| File | Lines | Kind | What |
|---|---|---|---|
| `evaluation/rebuild_reads.py` | L1-L67 | NEW FILE | Rebuilds `<set>_reads.fasta` from `<set>_fwd_reads.fasta` and the strand column of `<set>_reads.tsv` (minus-strand reads reverse-complemented back); writes `<set>_reads.rebuilt.fasta`; exits 1 unless the rebuilt file starts with the exact bytes of the damaged file. |
| `tests/test_rebuild_reads.py` | L1-L32 | NEW FILE | Truncated file, non-prefix file, no old file. ALL PASS. |
Note: the file on the laptop was overwritten by an rsync in the wrong direction (Aqua to laptop), so the original is gone; the rebuilt file is checked against the surviving 6.26 MB.

## Batch 31, addendum 2 - unique job names for real-read jobs (7 Dec 2026)
Why: PBS keeps only the first 15 characters of a job name (`hpc/submit.sh` L22), so every real-read job was named `b31_r_ecoli_hif`, `b31_r_ecoli_ont` or `real_ecoli_ont_`, and the jobs of one group wrote over each other's `.out`/`.err` logs in `~/lh_logs`. Results were not affected (they are saved under the full set name).
| File | Lines | Kind | What |
|---|---|---|---|
| `hpc/submit_batch31.sh` | L69 | EDIT | Job name `b31_r_$name` -> `b31_r_${name#ecoli_}` (e.g. `b31_r_ont_h_w1`, at most 15 characters). |
| `hpc/submit_real.sh` | L37 | EDIT | Job name `real_$name` -> `rl_${name#ecoli_}` (e.g. `rl_hifi_h_w1`). |
Applied on Aqua with the same two `sed` commands before submitting; `bash -n` passes.

## Batch 33 - one-command scripts for the Mac-Aqua round trip (7 Dec 2026)
Why: Aqua cannot reach GitHub, so every code update and result copy was a chain of pasted scp/ssh/tar commands, and one rsync in the wrong direction overwrote a good file. These scripts run on the Mac, ask for the password once (one shared ssh connection) and copy data Mac -> Aqua only, results Aqua -> Mac only.
| File | Lines | Kind | What |
|---|---|---|---|
| `tools/push_to_aqua.sh` | L1-L62 | NEW FILE | Checks the VPN, copies the committed code (git archive of hpc, tests, tools, evaluation without results, lexic_hash.cpp, README, RESOLVE_LOG; about 200 KB) and unpacks it in ~/lexichash, writes `.lh_code_version`; `--data` copies real_reads_out and prints read counts; `--run CMD` runs commands there as dry runs, `--submit` for real; ends with running/waiting job counts. |
| `tools/pull_from_aqua.sh` | L1-L30 | NEW FILE | Job counts and names; runs hpc/collect.sh on Aqua and copies the archive into ~/lexichash; `--status` for counts only. |
Tested in the sandbox with stub ssh/scp/nc/qstat commands (a fake Aqua home folder): code copy and version file, dry-run prefix reaches the command, `--submit` drops it, collect and copy back. Not yet run against the real Aqua.

## Batch 34 - baselines with the original software only (7 Dec 2026)
Why: a reviewer will compare against standard tools, and the paper's earlier MinHash rows used our own re-implementation of the sketching step. Decision (7 Dec): the paper uses only original software; the old MinHash table stays in the repository as records (marked at the top of the file).
| File | Lines | Kind | What |
|---|---|---|---|
| `evaluation/baseline_minimap2.py` | L1-L245 | NEW FILE | Runs minimap2 (official 2.31, `-x ava-ont`/`ava-pb`), reads its PAF; scores: matching bases, chaining score s1, overlap fraction from the PAF coordinates; same-strand lines only by default (`--strands`); all pairs and top 5n; time and peak memory with os.wait4. |
| `evaluation/baseline_mash.py` | L1-L84 | NEW FILE | Runs Mash (official 2.3 release; `sketch -i [-n]`, `dist`), score = Mash's shared-hash fraction; k 12/14/16/21, sketch 100/500/1000. |
| `evaluation/run_original.py` | L1-L123 | NEW FILE | Runs the authors' `run_module.py` (upstream commit 39eb919, untouched) for LexicHash and MinHash with `--no_rc`; reads their aln file (1-based ids for LexicHash, 0-based for MinHash, as their write_overlaps functions write them). |
| `evaluation/time_lexichash_cpp.py` | L1-L49 | NEW FILE | Times the C++ program with the settings of the original-code runs (no reverse complements, alpha 5). |
| `evaluation/baseline_summary.py` | L1-L166 | NEW FILE | One table: means over the 41 sets, paired differences with bootstrap intervals, run time and memory. |
| `hpc/job_orig.sh`, `hpc/submit_orig.sh`, `hpc/README.md` | L1-L18, L1-L33, L152-L164 | NEW FILE / ADD | Aqua jobs for the original MinHash (100 hashes, k 7-16, 4 jobs of 20 cores). |
| `tools/push_to_aqua.sh` | `--copy` option | EDIT | Copies a file into the Aqua home folder (used for the upstream tarball). |
| `evaluation/minhash_baseline.py`, `evaluation/results/minhash_nctc41/minhash_vs_lexichash.md` | L2-L3, L1-L2 | EDIT | "Records only, not used in the paper" notes. |
| `evaluation/results/baselines/` | - | NEW | README, summary.md, summary_long.csv, per-set raw results. |
Checks: the copy in `LexicHash-main/` differs from upstream (LexicHash.py, utils/metric_utils.py), so a clean upstream checkout was used. The NCTC truth lists same-strand overlaps only: on NCTC1080, 3,778 of the 4,176 pairs minimap2 finds that the truth lacks are opposite-strand; with them counted minimap2 scores AUPRC 0.66 instead of 0.99. The first C++ timing (inside baseline_minimap2.py, 5 sets) ran with reverse complements and is not used; the table uses time_lexichash_cpp.py.
Results (41 NCTC sets, all pairs, mean AUPRC): minimap2 ava-pb 0.990 (overlap fraction), ava-ont 0.974. At 500 masks/hashes: our exp-decay (0.02, all masks) 0.950, Mash k=12 0.947 (difference +0.003, interval -0.002 to +0.011), our mean of top 100 0.939, original LexicHash (authors' code) 0.797, our C++ max-y 0.799. Mash k=12 with 1000 hashes 0.963. At 100 masks/hashes (the paper's setting): our exp-decay (0.1, top 100) 0.853, Mash k=12 0.746 (+0.107, +0.095 to +0.120, better on 41 of 41), original LexicHash 0.704, our C++ max-y 0.716; mean of top 100 collapses to 0.612 at 100 masks (it averages all masks). Every LexicHash setting trails minimap2 on all 41 sets. Run time, one thread, 500 masks: minimap2 2.5 s, Mash (k=12) 7.0 s, original LexicHash 34.1 s, our C++ 38.5 s (fast sketching 24.1 s); peak memory our C++ 41 MB, original 153 MB.
Limits: Mash's k=12 is the best of the four k tried, chosen after seeing the results (favours Mash); one machine with 2 cores; the original MinHash rows are pending (Aqua).

## Batch 35 - Aqua results of 7 Dec: held-out check, alpha 10/20 pools, E3 on HiFi, E4 on 5 NCTC sets (8 Dec 2026)
Why: results of the jobs submitted on 7 Dec (archive lh_results_20261208_0112.tar.gz); no code change.
| File | Lines | Kind | What |
|---|---|---|---|
| `evaluation/results/real_reads/alpha_heldout/` | - | NEW | Per-set summaries of the 12 real-read sets with pools alpha 5, 10, 20; `heldout_check.md` (evaluation/heldout_check.py, rule fixed on 7 Dec before the results); `alpha_pools.md`. |
| `evaluation/results/batch31/e3_real/` | - | NEW | Homopolymer reductions on the 6 HiFi sets (`reductions_summary.md`, per-set summaries). ONT sets still queued. |
| `evaluation/results/batch31/e4_nctc/` | - | NEW | Edit-tolerant match on 5 NCTC sets (`e4_nctc_summary.md`); the other 36 were taken out of the queue and are resubmitted. |
Results. Held-out check (primary: exp-decay 0.02 over all masks minus exp-decay 0.1 top 100, all pairs): HiFi +0.178 (3 of 3, +0.173 to +0.184), Nanopore +0.024 (3 of 3, +0.022 to +0.027), so the scorer picked after seeing the first sets holds on new sets; on Nanopore the mean of top 100 is 0.006 higher than the candidate (secondary). Pools: alpha 5 holds 64-65 % (HiFi) and 59 % (Nanopore) of true pairs, alpha 10 99-100 % and 95-96 %, alpha 20 about 100 %; with alpha 10 the candidate reaches 0.984-0.994 (HiFi) and 0.903-0.914 (Nanopore). E3 HiFi: hpc changes all-pairs AUPRC by -0.001 to +0.003 (no effect, as expected for accurate reads). E4 NCTC (5 sets, min run 8, all pairs): +0.008 (exp-decay 0.1 top 100 and 0.02 all), +0.024 (count y >= 14); pool +0.002 to +0.011; meets the +0.005 threshold on all pairs.

## Batch 34, addendum - Aqua's git has no `-C` (8 Dec 2026)
| File | Lines | Kind | What |
|---|---|---|---|
| `evaluation/run_original.py` | L42 | EDIT | `git -C DIR rev-parse` -> `git rev-parse` with `cwd=DIR` (Aqua's git 1.x refused `-C`; the upstream commit would have been recorded as "unknown"). |
| `hpc/README.md` | L157 | EDIT | Same for the check command. |

## Batch 36 - draft paper figures (8 Dec 2026)
Why: the paper presents results as the original LexicHash paper does (per-set scatter, example precision-recall curves) plus a summary table; ROC curves are left out of the main figures because AUROC is at or above 0.99 for nearly every method.
| File | Lines | Kind | What |
|---|---|---|---|
| `evaluation/pr_curve_scores.py` | L1-L90 | NEW FILE | Per-pair scores of all methods on one data set (our C++ scores, the authors' LexicHash, Mash k=12 at 500 and 1,000, minimap2 ava-pb) saved as .npz for precision-recall curves; runs the authors' code with PYTHONPATH set to the upstream folder (PYTHONSAFEPATH in the analysis kernel had hidden its package). |
| `evaluation/results/figures/` | - | NEW | `fig_baselines_sketch_size.png`, `fig_pr_curves.png`, README. |
Observation: on NCTC4672 Mash's highest-scoring pairs are mostly false (precision near 0 at the lowest recall), and our scores stay above 0.95 precision up to recall 0.8.

## Batch 37 - mechanism of the substitution-versus-indel gap (8 Dec 2026)
Why: batch 31 found substitutions harder than indels at equal error (opposite of H1). Papers read first (Claude Doc "Reading notes: papers for the match-length model"); plan and predictions committed before any result (c2a3def).
| File | Lines | Kind | What |
|---|---|---|---|
| `evaluation/PLAN_batch37_matchlength.md` | L1-L38 | NEW FILE | Steps, predictions P1-P6, decision rule. |
| `evaluation/matchlength_model.py` | L1-L284 | NEW FILE | Instrumented sketch (same values as the C++ program, 3,000 of 3,000), mutation with homology map (same draws as error_model.py), random-hash ablation (splitmix64), per-cell statistics, window bookkeeping. |
| `evaluation/results/batch37/` | - | NEW | README with results, per-cell CSVs, decomposition, model check against E1. |
Result in one line: the gap is mostly anchor agreement (62-97 % per seed); it comes from window bookkeeping, displacement, shifted anchors and, specific to LexicHash, substitutions in the mask-preferred prefix never keeping the anchor; it does not depend on the mask order (random-hash selection keeps it) or on runs; homopolymer-clustered indels make matches longer. Predictions P1, P4, P5 fail; P2, P6 not supported; P3's magnitude wrong. Details and limits in the README.

### Batch 37 addendum - shifted anchors (8 Dec 2026)
- `evaluation/matchlength_model.py`: new function `shifted_probe` at the end of the file (about 40 lines). For non-homologous anchors that
  still share y >= 14 it records the offset of the copy's anchor in source coordinates, events within 2 bases of the anchor start, whether
  the start sits in a run of two equal bases (`x_start_in_run`) and whether the copy's anchor starts on an inserted base that copies a
  neighbour (`inserted_copies_neighbour`). Why: assumptions-log item U14 ("shifted anchors are measured, not explained").
- `evaluation/results/batch37/shifted_anchor_probe.csv`: 119 rows (e = 0.15, indels only, seeds 1-2, 20 pairs each, seeds 9000+seed).
- `evaluation/results/batch37/README.md`, mechanism 4: follow-up paragraph added; "generic" sentence changed. Why: 109 of 119 cases are an
  indel inside a two-base run at the anchor's start, so the error model's position map labels an equivalent alignment as a different anchor.
  The gap ratio is unchanged; only its attribution moves from "shifted" to anchor agreement. Not recomputed on the main grid (flagged).

### LaTeX draft of the manuscript (8 Dec 2026)
- New folder `manuscript/`: `main.tex` (about 330 lines), `references.bib` (18 entries), `figures/` (copies of the two draft figures),
  `README.md`, `.gitignore`, and the built `main.pdf` (12 pages). Why: overnight instruction to draft the full LaTeX manuscript once
  the other tasks were done. Text and numbers copied from the manuscript doc (revision 32); additions listed in `manuscript/README.md`.
  Open items are red `[FLAG]` marks in the PDF. DOIs checked against Crossref; data-set citations not yet checked (flagged).

### Aqua results pulled 8 Dec 2026, 20:08 IST (archive lh_results_20261208_2008.tar.gz)
- `evaluation/results/baselines/original_minhash/` (41 CSVs, new): the authors' MinHash, 100 hashes, k 7-16, one run, upstream 39eb919
  (Aqua, 20 threads, so its times are not used). `summary.md` and `summary_long.csv` regenerated with `--original-minhash`; rows without
  MinHash are unchanged (checked by diff). Best k = 12: mean AUPRC 0.733 all pairs (0.737 with k chosen per set). Exp-decay (0.1, top 100)
  at 100 masks minus MinHash k=12: +0.121 (+0.106 to +0.137, 41 of 41); our C++ max-y minus MinHash k=12: -0.017 (-0.041 to +0.008).
- `evaluation/results/batch31/e3_real/`: the 6 Nanopore sets added (`ecoli_ont*` summary, group and reduction-stats files);
  `reductions_summary.md` regenerated from the full per-row CSVs of the archive (HiFi rows unchanged). Nanopore, all pairs: hpc +0.0010
  (default) and -0.0023 (all-masks decay), cap2 +0.0051 and +0.0037.
- `evaluation/e4_nctc_summary.py` (new, about 45 lines): writes `e4_nctc_summary.md` from the per-set summaries; checked to reproduce the
  earlier 5-set table exactly. `evaluation/results/batch31/e4_nctc/`: 10 more sets (15 of 41). Minimum continuation 8, all pairs:
  +0.0083 (decay 0.1), +0.0076 (decay 0.02, all), +0.0213 (count y >= 14); alpha-5 pool +0.0011 to +0.0090.
- Manuscript doc sections 3.2, 3.8, 3.9 and Open items, and `manuscript/main.tex`, updated with these numbers.

### Batch 37 addendum 2 - ambiguity-aware homology on the main grid (8 Dec 2026, C13)
- `evaluation/matchlength_model.py`: new function `equivalent_anchor` (about 25 lines, before `run_cell`); `run_cell` computes
  `hom_amb = hom | equivalent_anchor(...)` right after the event arrays and returns it as a new key. No random draws added, so every
  earlier output is unchanged (checked: 24 cells reproduce the stored P(y >= 14) and pi exactly).
- New `evaluation/results/batch37/main_grid_ambiguity_aware.csv` (24 cells: e 0.05-0.20, s 0 and 1, seeds 1-3, 40 pairs, 500 masks) and
  `decomposition_ambiguity_aware.csv` (per e and seed: old and new anchor share, prefix share, remainder).
- `evaluation/results/batch37/README.md`, mechanism 4: paragraph on the recomputed split. Why: C13 left the 62-97 % anchor share as a
  lower bound. Result: anchor share 87-106 % (means per error rate), 78-124 % per seed; the remainder ("shifted") is 0.0-0.8 %.

### U1 - truth thresholds 0.1, 0.2, 0.3 (8 Dec 2026)
- `evaluation/threshold_rescore.py` (new, about 150 lines): per NCTC set, scores all pairs once with every method (ours at 100 and 500
  masks with the five fixed scorers, mask seed 1, `--sketch_impl fast` binary from branch sketch-speed, whose sketches are byte-identical
  to `ref`; the authors' LexicHash at 100 and 500, one run; Mash k=12 at 100, 500 and 1,000; minimap2 ava-pb), then AUPRC at theta 0.1,
  0.2, 0.3. Asserts that its theta >= 0.2 labels equal lh_eval's. Why: the baseline table stored only per-set AUPRC at 0.2, not
  per-pair scores, so the methods had to be re-run (about 1 hour on 2 cores).
- `evaluation/threshold_summary.py` (new, about 90 lines) and `evaluation/results/threshold/` (41 CSVs, `summary.md`).
- Check: the 0.2 column reproduces the baseline table within 0.001 for every method (single seed against 3 seeds for ours).
- Result: at 100 per read exp-decay (0.1, top 100) beats Mash k=12 on 41 of 41 sets at every threshold (+0.125, +0.107, +0.091) and the
  authors' LexicHash too; minimap2 beats every LexicHash setting at every threshold; Mash with 1,000 hashes beats our best 500-mask score
  at every threshold (39 of 41). At 500 the all-masks decay against Mash k=12 goes from +0.009 (+0.003 to +0.016) at 0.1 to +0.004
  (-0.001 to +0.011) at 0.2 and +0.000 (-0.005 to +0.009; better on 12 of 41) at 0.3; the top-100 decay goes from +0.015 to -0.022.

### Reading, 9 Dec 2026 (no code change)
- LexicHash supplement (btad652, 11 pages) and Na et al. 2003 (truncated suffix trees) read from PDFs supplied by Anumita; notes in the
  sketching literature-review doc. The supplement gives no sketching algorithm; its Section B already averages the top x = 2-8 match
  lengths for the strobemers comparison, so `manuscript/main.tex` gets a flag on contribution 1 (cite it). Manuscript doc Open items and
  change log row 39 updated the same way.

### Batch 38 cross-reference (9 Dec 2026)
- `manuscript/main.tex`, Section 3.5: provisional paragraph on the bitmap and suffix-array sketching (byte-identical to the reference on
  41 NCTC sets; one thread, 500 masks: 48.9 s reference, 1.93 s bitmap, 1.43 s suffix array, Mash 6.64 s, minimap2 2.80 s), with a
  flag to repeat the timings. Code, tests and results are on branch `sketch-speed` (commits 9c2038d, 18414d3, 2d939a1; its RESOLVE_LOG,
  batch 38). Abstract left unchanged until the timings are repeated.

## Batch 31 (completion) - E4 tolerant match on all 41 NCTC sets (branch `seed-paper-experiments`, 9 Dec 2026)
The last Aqua jobs of batch 31 finished (pulled 9 Dec 15:24, `lh_results_20261209_1524.tar.gz`). All 41 `<set>_summary.csv` files
were checked: 33 rows each, the same header and the same (pool, scorer, variant) rows in all 41, no missing values; the 15 sets
pulled earlier are byte-identical to before.

| File | Lines | Kind | What |
|---|---|---|---|
| `evaluation/results/batch31/e4_nctc/NCTC*.csv`, `NCTC*_summary.csv` | all | NEW | The 26 remaining sets (per-pair scores and summaries). |
| `evaluation/results/batch31/e4_nctc/e4_nctc_summary.md` | all | REGENERATED | `evaluation/e4_nctc_summary.py` over 41 sets. |
| `manuscript/main.tex` | L297 | EDIT | E4 sentence now on all 41 sets; flag removed. Old: "On 15 of the 41 NCTC sets (the rest are running), with a minimum continuation of 8, the gain is +0.008 for both decays and +0.021 for the count of y >= 14 over all pairs, and +0.001 to +0.009 in the alpha=5 pool." New: "On all 41 NCTC sets, with a minimum continuation of 8, the gain over all pairs is +0.009 for both decays and +0.025 for the count of y >= 14 (positive on 41 of 41 sets for each), and +0.001 to +0.011 in the alpha=5 pool (positive on 41 of 41 sets for the top-100 decay and the count, 39 of 41 for the all-masks decay)." |
| `manuscript/main.pdf` | - | REBUILT | |

41-set means (minimum continuation 8, gain over exact, all pairs / alpha-5 pool): count y>=14 +0.0254 / +0.0114; all-masks decay
+0.0090 / +0.0013; top-100 decay +0.0093 / +0.0053; max y -0.0069 / +0.0024 (positive on 10 and 19 of 41 sets). Without a minimum
continuation the count gains +0.0383 over all pairs. The 15-set conclusions hold.

## Manuscript - sketch construction written up as a method (branch `seed-paper-experiments`, 9 Dec 2026)
Follows the structure agreed on 9 Dec: reference algorithm and its cost, bitmap first phase with its fallback, truncated suffix array,
cost table, identity checks, then scaling and the mask-count crossover in Results. Sources: branch `sketch-speed`, RESOLVE_LOG
batches 38-40 there, `evaluation/results/batch38` and `batch39` there. Every timing is still from the shared sandbox and carries a flag.
New references (DOIs resolved against Crossref on 9 Dec; none retracted; all three read in full for the literature review):
Abouelhoda et al. 2004, Na et al. 2003, Baeza-Yates and Gonnet 1992.

| File | Lines | Kind | What |
|---|---|---|---|
| `manuscript/main.tex` | L48 | NEW | Contribution: two exact accelerations of sketch construction. |
| `manuscript/main.tex` | L64-L89 | NEW | Methods: "Sketch construction" (the code's selection rule: codes A0 T1 G2 C3, ranks (b - m_j) mod 4 rather than the paper's XOR, ended substrings worst, leftmost tie, padding can add to y; reference cost), "Bitmap first phase", "Truncated suffix array", Table `tab:sketchcost`, "Checks of identical output", "Timing of the sketching versions" (flag: replace with the dedicated-node runs). |
| `manuscript/main.tex` | L173, L240 | EDIT | `\code{--...}` written `\code{-{}-...}` so the two hyphens print (they were printing as one: `--no_rc`, `--sketch_impl`); no change of wording. |
| `manuscript/main.tex` | L244-L247 | NEW | Results 3.5: "Scaling with read length (provisional)" and "Choosing between the two versions (provisional)", from batch 39. |
| `manuscript/main.tex` | L335-L336 | NEW | Related work: the three data structures, and that no method for many minimum queries under per-query orders was found (searches not exhaustive). |
| `manuscript/references.bib` | end | NEW | `abouelhoda2004esa`, `na2003tst`, `baezayates1992shiftor`. |
| `manuscript/main.pdf` | - | REBUILT | |

Not yet in the LaTeX: seven rewordings laid as suggestions in the manuscript doc (abstract speed sentence; last contribution; Section 3.5
"no speed claim" sentence, cluster sentence and provisional-timing sentence; limitations "Speed"; open items). They go into the LaTeX
once accepted.

## Batch 41 - the original authors' top-x rule against our scores (branch `seed-paper-experiments`, 9 Dec 2026)
Why: the LexicHash supplement (Section B, "Details of the comparison to strobemers", read from the PDF the user supplied) scores a
pair by the average of its x largest match lengths, x = 2, 3, 4, 8 for 100, 200, 500, 1,000 masks, to damp spurious matches from
short repeats. Our scores extend that idea, so the paper must compare against it (open item U18).

| File | Lines | Kind | What |
|---|---|---|---|
| `evaluation/supp_topx.py` | all | NEW | Same runs as the baseline table (C++, mask seeds 1-3, no rc, 100 and 500 masks, alpha 5; pools pipeline_a5 and all_pairs; theta 0.2) scored with `scorer_ablation.apply_scorers` unchanged, its scorer lists narrowed to max-y, mean of top 2/3/4/8/100 and exp-decay (0.1, top 100). Run with the sketch-speed binary through a wrapper adding `--sketch_impl sa` (byte-identical sketches). |
| `evaluation/supp_topx_summary.py` | all | NEW | Means per set over seeds, paired differences against the authors' rule (top 2 at 100 masks, top 4 at 500) with bootstrap 95 % intervals over sets (5,000, seed 0), and a check of max-y, mean of top 100 and exp-decay against the earlier per-set results. |
| `evaluation/results/batch41/` | all | NEW | 41 per-set CSVs, `per_dataset.csv`, `summary.md`. |

Check: all 492 reused values (246 at 500 masks against `results/nctc41_aqua/runs`, 246 at 100 against
`results/baselines/lexichash_100masks`) agree to within 3.3e-16.

Result, mean AUPRC (alpha-5 pool / all pairs):
- 500 masks: max-y 0.776 / 0.799; authors' rule (top 4) 0.864 / 0.900; top 8 0.889 / 0.929; mean of top 100 0.914 / 0.939;
  exp-decay 0.899 / 0.941. Ours minus the rule: mean of top 100 +0.051 (+0.044 to +0.058, 41 of 41) / +0.039 (+0.027 to +0.050,
  36 of 41); exp-decay +0.035 (+0.030 to +0.041, 41 of 41) / +0.041 (+0.035 to +0.047, 41 of 41). The rule minus max-y +0.088 /
  +0.101 (41 of 41).
- 100 masks: max-y 0.691 / 0.716; authors' rule (top 2) 0.749 / 0.793; exp-decay 0.796 / 0.853 (+0.047 and +0.061, 41 of 41);
  mean of top 100 0.770 / 0.612 (+0.021, 32 of 41 / -0.181, 0 of 41: at 100 masks it averages every mask).
- Reading: 64 % (mean of top 100) to 72 % (exp-decay) of the gain over max-y in the pool at 500 masks is already given by the
  authors' averaging of a few top matches; using many more adds the rest, on every data set.

## Manuscript - dedicated-node timings and the authors' top-x rule (branch `seed-paper-experiments`, 9 Dec 2026)
Sources: `sketch-speed` RESOLVE_LOG batch 40 (results) and `evaluation/results/batch40` there; batch 41 above.

| File | Lines | Kind | What |
|---|---|---|---|
| `manuscript/main.tex` | L88 | EDIT | Methods, timing: the shared-machine sentence and its flag replaced by the cluster nodes (Xeon Gold 6248, whole node, g++ 13.3.0, official Mash and minimap2 binaries), three repeats on three nodes, per-set medians absorbing 6 of 1,353 file-system stalls; shared machine gave the same conclusions. |
| `manuscript/main.tex` | L143-L144 | NEW | Results 3.1, "Against the original authors' averaging": the supplement's top-x rule (Section B) on the same runs, with the batch 41 numbers. |
| `manuscript/main.tex` | L242 (now L244) | EDIT | 3.5: the `fast` paragraph's "It has not been timed on a cluster" replaced by its cluster speed-up (1.8 times). |
| `manuscript/main.tex` | L244, L246, L248 (now) | EDIT | 3.5: "Faster sketching with identical output", "Scaling with read length" and "Choosing between the two versions" rewritten with the cluster numbers (were sandbox numbers marked provisional, with flags); sandbox figures kept as a comparison. The 300-mask rule was checked per set: it picks the faster version on every set on the cluster and is at most 0.098 s (8 %) slower on the sandbox, at 300 masks only. |
| `manuscript/main.pdf` | - | REBUILT | |

Manuscript doc: the same four paragraphs and the new 3.1 paragraph edited directly; five stale suggestion cards withdrawn and three laid
again with the cluster numbers (abstract speed sentence, limitations "Speed", open items); two new cards (abstract: "averaging the
4 longest, as the original supplement did, gives 0.864"; contribution 1: "extending the original authors' average of the top 2 to
8 matches, evaluated against that rule"). Not yet in the LaTeX: the cards, until accepted.

## Batch 42 - Mash and minimap2 on the real E. coli reads (branch `seed-paper-experiments`, 10 Dec 2026)

Why: Section 3.6 compared LexicHash scores only with each other; the baselines had been run on NCTC alone. These runs need no
cluster, so they were done before the Aqua shutdown of 17 Dec on the sandbox (two cores, one thread per run).

- `evaluation/results/batch42/` (new): `run_baselines.sh` (runs evaluation/baseline_minimap2.py and baseline_mash.py per set,
  official minimap2 2.31 and Mash 2.3 binaries), `runs/` (48 CSVs: 12 sets x mixed/fwd x 2 tools), `lexichash_summaries/` (the 12
  LexicHash per-set summaries from the Aqua real-read run, copied so the comparison is reproducible), `summary.md`,
  `baselines_all_pairs_long.csv`, README.
- `evaluation/real_baselines_summary.py` (new): tables of mean AUPRC per read type (mixed: Mash canonical, minimap2 both strands,
  LexicHash strand-aware; fwd copies in same-strand modes), per-set differences, run times.
- `manuscript/main.tex`: Section 3.6, new paragraph after the alpha-pool paragraph and new Table `tab:realbase`; Limitations
  bullet "Not better than Mash or minimap2", one sentence added for real reads.
- Result (all pairs, theta >= 0.2): HiFi, the all-masks decay is within 0.003 of Mash k=12 (500) and minimap2 on every set
  (0.992/0.995 against 0.993/0.996 and 0.993/0.996). Nanopore, Mash k=12 (500) beats the all-masks decay by 0.015 (6/6) and the
  mean of the top 100 by 0.010 (6/6); minimap2 ava-ont (0.990/0.992) beats every LexicHash score by >= 0.036 on every set. Both
  LexicHash scores beat Mash default k=21 (1,000 hashes) on 6/6 Nanopore sets (+0.019, +0.024).
- Checks: LexicHash means recomputed from the summaries match Table `tab:real` (0.992, 0.935) and the held-out values (0.995,
  0.939); minimap2 score is `theta_est`, as on NCTC.

## Batch 43 - bacterial simulations at depth 1 (branch `seed-paper-experiments`, 10 Dec 2026)

Why: P. falciparum could only be simulated at depth 1 and the bacteria at depth 3, so genome and depth were confounded (batch
26). Run on Aqua before the 17 Dec shutdown: `hpc/submit_simulate.sh --genomes ~/sim_genomes_bact --depth 1 --alphas "5 10 20"
--out-dir sim_rc_depth1 --walltime 12:00:00` (jobs 2722100-2722111, all finished); archive `lh_results_20261210_1629.tar.gz`.

- `evaluation/results/sim_rc_depth1/per_set/` (new): 60 files, 12 sets (4 bacteria x simulation seeds 1-3), same layout as
  `sim_rc/per_set` (reads and truth lists left out, as there).
- `evaluation/compare_sim_depth.py` (new) and `evaluation/results/batch43/summary.md`, `summary_long.csv`: bacteria depth 3,
  bacteria depth 1 and P. falciparum depth 1 side by side (mixed strands, strand-aware; all pairs and pools alpha 5/10/20).
- `manuscript/main.tex`: Section 3.4, the sentence "Depth 1 against depth 3 is confounded with the genome; a depth-1 bacterial run
  would separate them and is prepared but not run." replaced by the result; Methods "Simulated reads" now says depth 1 as a
  control; Limitations "Reverse complements" bullet mentions the 12 depth-1 sets.
- Result: depth-1 bacteria (about 370 reads, 0.64 true pairs per read; P. falciparum 0.62) score as at depth 3 over all pairs:
  max y 0.621 vs 0.609, exp-decay 0.799 vs 0.798, all-masks decay 0.793 vs 0.790 (P. falciparum 0.082, 0.634, 0.689). Alpha-5
  pool holds 92.0% of true pairs (depth 3: 86.3%; P. falciparum 46.4%). Strand-aware gain +0.433 vs +0.415 (exp-decay, all
  pairs). So the P. falciparum gap is the genome, not the depth. Still confounded: genome composition with genome size (about
  1,900 reads per P. falciparum set against 370).
- Checks: the summary from the repo folders is identical to the one from the raw Aqua archive.

## Batch 44 - the original paper's MinHash comparison checked (branch `seed-paper-experiments`, 12 Dec 2026)

Why: manuscript flag "compare with the original paper's own MinHash comparison before discussing it". The paper (Greenberg et al.
2023, btad652) was read in full (PubMed Central PMC10628434): Section 3.1 reports +20.9 % AUPRC and +14.7 % AUROC for LexicHash
over MinHash k=12 at 100 hash functions on 40 NCTC sets, NCTC2218 AUPRC 0.85 vs 0.73 and AUROC 0.98 vs 0.94 (k=10), runs with
reverse complements added.

- Existing 41-set numbers (authors' code, no reverse complements, all pairs, 100 hashes): LexicHash 0.704, MinHash k=12 0.733;
  per-set ratio -3.0 % (mean of ratios), -3.9 % (ratio of means), LexicHash ahead on 16/41; AUROC +1.3 %, ahead on 41/41.
- New `evaluation/results/batch44/`: the authors' code on NCTC2218 with and without reverse complements, scored with the authors'
  own `metric_utils.py` (README, run.sh, eval.py, output, raw alignment files). Reverse complements on: LexicHash 0.499, MinHash
  0.446 (AUROC 0.984, 0.934); off: 0.720, 0.770 (0.943, 0.938). The paper's direction appears only with reverse complements on;
  its AUPRC values are not reproduced in either setting. Cause not found (no fixed seed in the original code; truth file from the
  Spectral Jaccard Similarity repository, the paper's own may differ).
- `manuscript/main.tex` Section 3.2, strand paragraph: flag replaced by three sentences with these numbers.

## Literature and analysis - score-aware candidate retrieval (branch `seed-paper-experiments`, 12 Dec 2026)

No experiment, no code change. New file `literature/candidate_retrieval_log.md`: what our C++ and the authors' Python pair
collection do (traversal, duplicates, the T = alpha*n budget and the Python float-equality budget bug), a per-paper log
(Fagin-Lotem-Naor 2003 TA read in full; Xiao et al. 2009 top-k set similarity join and Theobald et al. 2004 via fetched full
text; Akbarinia et al. 2011 corrigendum only; minimap and minimap2 read in full; MMDS ch. 3 and Gionis et al. 1999 via fetched
full text), and the analysis: TA with level-wise sorted access from the prefix trees and O(1) random access is exact for every
monotone score; cost O(n m k_max + m |D(d_s)|), not bounded in T for non-max scores; guarantees G1/G2/G3 separated; weaker
guarantees (exact within C(t), per-run certificate, TA-theta, probabilistic). Second-mask refinement analysed as an LSH
AND-construction (reduces chance collisions, not repeat/composition collisions).

## Batch 45 - retrieval workload measured on existing data sets (branch `seed-paper-experiments`, 12 Dec 2026)

Measurement only, no method change. New: `evaluation/retrieval_workload.py`, `evaluation/retrieval_workload_summary.py`,
`evaluation/results/batch45/` (keyscore.c, run_all.sh, per_dataset/*.json for 54 sets, per_dataset_long.csv, per_dataset.md,
by_kind.md, README). Sketches regenerated with the stored runs' binary and settings (seed 1); stored seed-1 all-pairs AUPRC
reproduced to 3.3e-16 on 53 sets. `literature/candidate_retrieval_log.md` Section 8 (dated) holds the findings: certificate passes
on all HiFi and Nanopore sets for every score, fails on CLR for the mean of the top 100 and the all-masks decay at T = 5n (budget
larger than the true pairs; 99% of true pairs are in grouped pairs, D(14) = 3.0 T); |D| is 1.1-5.5 T except P. falciparum (94 T,
repeat-like large groups, few heavy masks); work dominated by across-mask rediscovery (76-99.5%) and within-mask nesting
(80-88%); null-model level prediction not supported (observed 19-32 against 15.5-16.8).

## Audit of batch 45 definitions (branch `seed-paper-experiments`, 12 Dec 2026)

New: `evaluation/audit_retrieval_workload.py` (independent recomputation from sketches by numpy XOR, no prefix trees, no
keyscore.c). `literature/candidate_retrieval_log.md`: new Section 9 (dated) with the definitions of keys, grades, D, K, E,
Etree, U, s_T and stop levels; result 54/54 sets with zero mismatches; what the audit does not cover (shared binary and
definitions; truth, recall, composition not recomputed); and a note that the C++ loop executes sum |g|^2 = 2 Etree + sum |g|
iterations per level, so Section 8's U counts unordered row pairs, about half the loop iterations. No result changed.

## Literature - Winnowmap and minimap2 read in depth (branch `seed-paper-experiments`, 12 Dec 2026)

New: `literature/winnowmap_minimap2_log.md`. Reading only, no experiments or methods. Sources: Jain et al. 2020 (fetch-tool
account of full text), Winnowmap v1.0 and current code, Li 2018 (LaTeX source; supplement not read, fetch rate limit), Li 2021
(LaTeX source), Li 2016, minimap2 v2.31 code and man page. Holds: Winnowmap selection steps, weighting maths (matches
Efraimidis-Spirakis in v1.0 code), the conservation guarantee's conditions and what it does not cover, occurrence bounds;
minimap2 filters (-f global per index part, --q-occ-frac query, -e rescue off in ava), chaining recurrence and the code's
different heuristic and gap cost, ava skips primary selection; seven paper/code discrepancies; the six LexicHash comparison
answers; side-by-side table; six unresolved questions.

## Winnowmap/minimap2 log, Addendum 1 (branch `seed-paper-experiments`, 12 Dec 2026)

`literature/winnowmap_minimap2_log.md`: the original text is kept; pointers "[... Addendum 1, An]" were added at 15 statements, plus
a new dated section, Addendum 1 (A1-A12). It covers:
- the hash as a deterministic stand-in for the weighted-order model;
- Bloom false positives changing sampling but not the guarantee;
- the anchor bound narrowed to per query, per index part, ava only;
- chaining described as an objective vs an approximate search;
- the Winnowmap v2 cutoff checked in code (5000, no preset override, both seeding paths);
- the positional convention and anchor-span wording;
- the minimap2 supplement (= man page 2.9-r746) read, revising discrepancies 4 and 6;
- the three-case chaining table;
- G1-G3 after downstream filtering;
- questions reprioritised;
- Winnowmap2 read (MCAS);
- a revised summary.

## Winnowmap/minimap2 log, Addendum 2 (branch `seed-paper-experiments`, 12 Dec 2026)

`literature/winnowmap_minimap2_log.md`: 7 pointers added (A4, A5, A8, A11 x3, A12) and a new dated section, Addendum 2 (B1-B7):
- B1: MCAS scoped to allelic bias in read-to-reference mapping; the candidate wording narrowed to initial all-vs-all pair
  generation.
- B2: identical copies qualified to substrings entirely inside indistinguishable copies.
- B3: colinearity vs overlap validation.
- B4: Winnowmap occurrence defaults pinned by tag. v1.0 has no cap; v1.01 caps map-ont at 1e-5; 5000 from commit e4e65c0
  (v1.1 on, incl. the evaluated v2.03 and master 72403b3). Winnowmap2's "Winnowmap v1.01" comparator is therefore not the
  unmasked v1.0 for ONT.
- B5: objective / search / reported result kept apart.
- B6: exact MCAS complexity vs the unbounded practical heuristic.
- B7: Winnowmap2's evidence boundary.

## Batch 46 - P. falciparum large groups and selected positions (branch `seed-paper-experiments`, 12 Dec 2026)

Measurement only, no method change.

New files:
- `evaluation/pf_groups/sketch_positions.cpp`: reconstructs selected positions by compiling sketch-speed `lexic_hash.cpp`
  unchanged and calling its own selection functions; checked equal to all 2,000,000 stored values.
- `evaluation/pf_groups/pf_groups_analysis.py`
- `evaluation/results/batch46/`: README, notebook with every cell, tables, examples, figure.

`literature/candidate_retrieval_log.md`:
- Section 8: one pointer added, withdrawing the batch-45 low-complexity / repeat-like split. The values had been decoded as
  mask ranks; they hold raw base codes.
- New dated Section 10 with measured / interpretation / unresolved.

Main numbers:
- sightings: 69.1% composition, 16.6% unexplained, 10.3% over-represented, 2.5% low complexity, 1.4% recorded overlap,
  0 with a supported alignment otherwise;
- for true pairs, 92.3% of matching masks lie inside both reads' overlap;
- 67-86% of unsupported keys match in only one mask.

## Batch 46, Addendum 1 (branch `seed-paper-experiments`, 12 Dec 2026)

`evaluation/results/batch46/README.md`: original text kept; 8 pointers and a dated Addendum 1 (D1-D6) added.
- D1: offset coherence made the central finding, always shown with the share of keys that have >= 2 matching masks.
- D2: composition stated as an association; the null simulation not run.
- D3: the geometric bound withdrawn. Paper (main text) on truth and downsampling cited; Supplementary B not read (rate limit).
  Truth-file checks added: 6,220 self lines; 8,424 recorded pairs with short alignments (median 2.0 kb); strong chains imply
  29 Mb.
- D4: dataset-calibrated supported-chain criterion, with Wilson intervals.
- D5: denominators, padded cells and repeat wording clarified.
- D6: positional audit: coherence stratified by match count and longest prefix, with a chance baseline;
  cross-validated logistic AUPRC 0.962 -> 0.969 overall, 0.754 -> 0.803 at 2-9 matching masks.

New files: `batch46_addendum1.ipynb`, `coherence_stratified.csv`; `unfiltered_alignment_check.csv` updated with intervals.
`literature/candidate_retrieval_log.md` Section 10: pointer to the addendum.

## Batches 47-48 and batch 46 Addendum 2 (branch `seed-paper-experiments`, 12 Dec 2026)

No retrieval change; batch-46 thresholds unchanged.
- **batch 46 README Addendum 2 (D7):** Supplementary Section B read. P. falciparum reads are a degree-selected subset (degree
  ≥ 40, minimap2 2.17, MAPQ 60). The truth file's partner counts were measured against the stated 5-20 (65.3% inside).
- **batch 47:** order-3 Markov null. New `evaluation/pf_groups/markov_reads.c`; README, null summary, real groups present in the
  null, per-mask volume, notebook.
- **batch 48:** seeds 2-4 with the same function (`seed_run`, which reproduces batch 46 on seed 1). README, seed summary table,
  per-seed JSON, notebook.
- `evaluation/pf_groups/pf_groups_analysis.py`: functions added (`run_sketch`, `level_groups`, `group_summary`, `setup_base`,
  `paf_best_by_score`, `classify_sightings`, `key_positional`, `seed_run`).
- `literature/candidate_retrieval_log.md`: new dated Section 11.

## Batch 48, Addendum 1 (branch `seed-paper-experiments`, 12 Dec 2026)

`evaluation/results/batch48/README.md` Addendum 1:
- E1: 95% read-cluster bootstrap intervals for the AUPRC gain from coherence. All four seeds are above zero: overall
  0.005-0.015; at 2-9 matching masks 0.036-0.104.
- E2: the 2-9 gain range corrected to 0.049-0.088; the subset was post hoc for seed 1 and pre-specified for seeds 2-4; seeds are
  not independent replicates; alignment features not added (circular with the truth).
- E3: the three claims and the cautions.

New file: `coherence_gain_ci.csv`.

## Batch 48 extension and batch 49 (branch `seed-paper-experiments`, 13 Dec 2026)

No retrieval change; batch-46 thresholds unchanged.
- **batch 48 Addendum 2:** seeds 5-20 (20 seeds in all).
  - New: `seed_summary_20.csv`, `seed_distribution_20.csv`, `fig_seed_variability.png`, `summary_seed{1..20}.json`, notebook.
  - `seed_run` now also records groups ≥ 25/50/100 rows and the count of masks with ≥ 10 A/T preferences (seeds 1-4 filled
    from their sketches).
- **batch 49 (new):** strain check (ENA/NCBI: SRR3194822 = P. falciparum 3D7); 3D7 reference GCA_000002765.3 downloaded from
  NCBI (MD5 checked, not committed); minimap2 2.31 mapping; group records for 189 groups; read-through junction analysis.
  - New functions in `pf_groups_analysis.py`: `load_ref_paf`, `project`, `cluster_loci`.
  - New files: README, `group_records.csv`, `member_rows.csv`, `mapping_command.txt`, notebook.
- **batch 47 Addendum 1:** the residual identified as read-through junction artefacts.
- `literature/candidate_retrieval_log.md`: dated Section 12.

## Wording corrections and batch 50 (branch `seed-paper-experiments`, 13 Dec 2026)

No retrieval change; no threshold change; no new download.
- `evaluation/results/batch47/README.md`: Addendum 2 added. Pointers *[Corrected in Addendum 2]* appended to three lines: the
  "about the size of the real reads' excess (58-72k)" bullet, the "close to the real-vs-null excess" sentence of Addendum 1, and
  the "mainly a sequencing-library artefact (hairpin read-through)" bullet. Why: a difference of totals is not an accounting;
  the group-by-group accounting (136,199 sightings absent from all nulls; junction groups 41.3%) replaces it. New files
  `b47_absent_from_null_accounting.csv`, `addendum2_accounting.py`.
- `evaluation/results/batch49/README.md`: Addendum 1 added. Pointers *[Corrected in Addendum 1]* appended to four lines in
  Interpretation: "close to ... (58-72k)", "not split at the adapter", "multi-copy genomic repeats explain almost nothing",
  "most of the residual is neither". Why: overstated share; unverified adapter cause renamed "forward/reverse read-through
  junction"; repeat statement narrowed to the 189 placed groups.
- New `evaluation/results/batch50/` (README, `read_table.csv`, `batch50_self_pairs.py`): self lines and both-strand truth pairs;
  the authors' evaluator keeps i = j truth keys (1,039 at θ ≥ 0.2) that no method can predict; `lh_eval.py` drops them.
- `literature/candidate_retrieval_log.md`: new Section 13; pointer *[Corrected in Section 13]* appended to the first
  interpretation bullet of Section 12.

## Batch 48, Addendum 3 (branch `seed-paper-experiments`, 13 Dec 2026)

`evaluation/results/batch48/README.md` Addendum 3: 95% read-cluster bootstrap intervals for the coherence AUPRC gain, seeds 5-20
(new file `coherence_gain_ci_5to20.csv`). All lower bounds above zero over 20 seeds. `literature/candidate_retrieval_log.md`
Section 13: one measured line added. No retrieval or threshold change.

## Batch 48, Addendum 4 (branch `seed-paper-experiments`, 13 Dec 2026)

`evaluation/results/batch48/README.md`: Addendum 4 added, with a pointer above the Addendum 3 table. It defines "all keys" as keys with
≥ 2 matching masks, states the base model and what the intervals cover, and adds the share of the remaining AUPRC gap closed
(computed from the existing `summary_seed*.json`). Why: "all keys" was imprecise and the 2-9 vs all comparison ignored headroom.
`literature/candidate_retrieval_log.md` Section 13: full-run download marked "Deferred, not done"; scope sentence added to the
seeds 5-20 line.
- Figure added to batch 48: `fig_coherence_gain_by_seed.png` with its script and data (per-seed gains with intervals, and the
  share of the gap closed). Files list appended at the end of Addendum 4.

## Manuscript: real P. falciparum candidate groups and positional coherence (branch `seed-paper-experiments`, 13 Dec 2026)

`manuscript/main.tex` (new content only; no existing sentence reworded):
- Methods: new paragraphs "Candidate groups on real \Pf\ reads" before `\section{Results}` (data, selection, truth without self
  lines, groups, sightings, matching masks, one-offset rule, over-represented rule, Markov null, 3D7 mapping, coherence models).
- Results: new subsection `sec:pf` before `\section{Related work}`: what fills the large groups (batches 46-47, 47 Add. 2, 49),
  positional coherence with a table and Figure `fig:coherence` (batch 48 Add. 1-4), the truth file's self lines and strands
  (batch 50). Two `\flag`s: adapter identity; whether the published Pf figures used the authors' evaluator.
- Limitations: new item "Real \Pf\ candidate groups"; a `\flag` appended to the end of the "Reverse complements" item.
- New `manuscript/figures/fig_coherence_gain_by_seed.png` (copy of the batch 48 figure); `main.pdf` rebuilt (19 pages).

## Reading log: union–find with offsets and parity, string graphs, best-overlap graphs (branch `seed-paper-experiments`, 15 Dec 2026)

New `literature/union_find_overlap_log.md`: per-paper extraction (formulation, assumptions, complexity, contradictory/noisy
constraints, what transfers, what needs adaptation) for Tarjan 1975, Lesbre et al. 2025 (labeled union–find), Kececioglu &
Myers 1995, Myers 2005, Miller et al. 2008 and Koren et al. 2017, plus a section on the user's four questions that separates
established results from our extrapolations. No code, experiment or design. DOIs checked against Crossref (none retracted).
- 15 Dec: `literature/union_find_overlap_log.md` Addendum 1, with a pointer at the direction-B line. Narrows "the global problem with
  contradictions is NP-hard" to what Kececioglu & Myers prove (ORIENT and BRANCHING), not LexicHash candidate retrieval.

## Coordinate map derivation and second reading pass (branch `seed-paper-experiments`, 15 Dec 2026)

- New `literature/coordinate_map_and_lsh_log.md`.
  - Part 1: reverse-complement coordinate map traced through the original Python (LexicHash.py lines 101–108, 135–138, 163, 182, 192, 194–207, 341), the reference C++ (lexic_hash.cpp lines 156, 265, 475–493, 895–923) and our offset code (pf_groups_analysis.py lines 186–206, 353–380).
  - Derivation, with a synthetic unit check of the algebra (no real data): the '−' offset d in our code equals the exact anti-diagonal invariant + 1 (harmless for coherence).
  - Code-established hazards: padding rank, and repeat copies chosen differently on the two strands.
  - Part 2: Broder 1997, Indyk & Motwani 1998 (journal version 2012), MMDS ch. 3, MHAP (2014 preprint), Westbrook & Tarjan 1989 (definition only) and the Galil & Italiano survey.
- `literature/union_find_overlap_log.md`: Addendum 2 (MHAP version; dynamic-connectivity deferral reconsidered), with pointers at the two affected lines.
- No analysis batch, retrieval change or parameter change.
- 15 Dec: `literature/coordinate_map_and_lsh_log.md`, new section "Review, 15 Dec 2026", recording the six agreed findings, the
  three questions for the next pass (padding audit, MHAP median estimator under repeats, dynamic edge-deletion structures) and the
  items still held.

## Padding audit; MHAP median and edge-deletion reading (branch `seed-paper-experiments`, 15 Dec 2026)

Review questions (a)–(c). Code and synthetic reads only; no real data, analysis batch, retrieval or parameter change.
- New `evaluation/padding_audit/padding_audit.py`: hand-built cases with the original Python; five random synthetic sets with the
  reference C++ (via `evaluation/pf_groups/sketch_positions.cpp`, unchanged), plus a Python/C++ value cross-check including padded
  picks. New `padding_audit_results.json` (its output) and `PADDING_AUDIT.md` (findings: padding never creates a candidate;
  it can raise *y* up to 32 under every mask; our offsets do not depend on *y*).
- New `literature/mhap_median_and_dynamic_connectivity_log.md`: MHAP second stage read in its source (commit `f21c20a`), with the
  majority lemma for the median; Holm et al. 2001, Henzinger & King 1999, Chen & Böhlen 2025 (six-item extraction); scale
  arithmetic for the 2,000-read set. DOIs checked (none retracted).
- `literature/coordinate_map_and_lsh_log.md`:
  - Part 1.3 (iv): pointer "*[Narrowed: Addendum 1, 15 Dec 2026 — offsets do not depend on y.]*" added at the start of the item.
  - Part 1.5 item 2: pointer "*[Narrowed: Addendum 1 — needed only where block extents or MAXY are used.]*" added.
  - Review section, questions (a), (b), (c): an "*[Answered: …]*" pointer added at the start of each.
  - New "Addendum 1 (15 Dec 2026)" at the end: *d* is independent of *y*, so the exclusion rule of 1.3 (iv) applies only to
    block extents and MAXY. Why: the padding audit's algebra (D4).
- New `literature/assumptions_log.md`: confirmed facts and open hypotheses from this pass, kept apart.

## Validation plan for offsets, padding and chain drift (branch `seed-paper-experiments`, 15 Dec 2026)

Proposal only; nothing run.
- New `evaluation/PLAN_offset_validation.md`: NCTC (41 sets) primary, malaria complementary; definitions fixed in advance for
  padding (P1–P3), within-pair ambiguity (A1–A4), truth with placement ambiguity, and across-chain drift (D1–D3); approvals needed.
- `literature/coordinate_map_and_lsh_log.md`: new section "Review, 15 Dec 2026 (second)" at the end recording the decisions.
- `literature/assumptions_log.md`: one confirmed fact (NCTC technology, truth format, strand mix) and two hypotheses added.

## Validation approved; definitions fixed before running (branch `seed-paper-experiments`, 15 Dec 2026)

- `evaluation/PLAN_offset_validation.md`: new "Addendum 1" at the end — the approval and its limits, clarifications A (cluster span
  first-class) and B (median representative), masks not treated as replicates, cohort roles, run location, and eight
  implementation details for step 1 (runs, pairing, populations, singletons, single-cluster edges, triangle closure, value-based
  P3 cutoff, strata). Written before any step-1 run.
- `evaluation/pf_groups/sketch_positions.cpp`: header comment line 10 and lines 88–91 added — also writes `len.bin` (read lengths
  after `read_fasta`'s cleaning), needed for offsets on reads whose FASTA contains non-ACGT characters. No other change.

## Offset validation run: provenance, deviations and results (branch `seed-paper-experiments`, 15 Dec 2026)

Steps 1–6 of the approved sequence. No change to retrieval, MAXY or coherence scoring, thresholds, or the set of data sets.
- `evaluation/PLAN_offset_validation.md`, each addendum committed before the runs it governs:
  - Addendum 2: assembly provenance rules and the mapping gate (≥ 90% of reads primary-covered ≥ 50%, median identity ≥ 0.75,
    GC within 0.02); fetch routes (ENA portal API, NCBI genomes FTP) because the ENA FASTA endpoint was refused here.
  - Addendum 3: the SJS truth is same-orientation only; fixed step-3/4/5 details (placements, anchored label, A3 cluster choice,
    A4 (i), D2, D3 walks with seed 1, strata, simulation design, *E. coli* and malaria truth).
  - Addendum 4 (deviation): CIGAR-local truth added beside the anchored truth. Why: on the NCTC1080 seed-1 test run the anchored
    label disagreed with an edge's own label by a median 149 bp (indel drift). Seen before it: that one test run.
  - Addendum 5 (deviation): A3 genome-position verdict. Why: the Addendum-4 rule dropped clusters whose locus the other read does
    not cover, which is where wrong-copy clusters fall. Seen before it: NCTC step-3 A3 under the anchored and CIGAR truths.
- New `evaluation/offset_validation/`: `ovlib.py` (offsets, clusters, triangles, placements, truth labels, repeat statistics),
  `step1_noref.py`, `step2_provenance.py`, `step3_ref.py`, `run_steps3to5.py`, `summarise.py`.
- Fixes found during the run, before final numbers: `ovlib.repeat_stats` failed on contigs shorter than a hash level (fixed;
  NCTC step 3 and malaria rerun, malaria strata unchanged); the reverse-complement table in the first repeat code was wrong
  (rewritten and tested on synthetic inverted and direct repeats).
- New `evaluation/results/offset_validation/`: result CSVs for steps 1, 3, 4 and 5, `step2_provenance.tsv`, `step2_gate.tsv`,
  `per_dataset_results.md` (per data set, seeds side by side; pooled secondary), `fig_offset_validation.png`, and `README.md`
  (consolidated interpretation). Per-key and per-triangle tables, mappings and assemblies are not committed (regenerable).
- Data sets: all 41 NCTC sets matched an assembly on the same BioSample; NCTC4450, NCTC4672 (coverage) and NCTC5052 (GC alone)
  failed the gate and are marked unavailable for reference-based steps; no substitute assembly was used.
- `evaluation/README.md`: batch 12, pointer "*[Scope: Addendum, 15 Dec 2026 …]*" added after the "at most 1.5 %" sentence, and a
  dated addendum at the end. Why: that share describes the truth file, not the reads (21–41% of overlapping pairs are on opposite
  strands on the references).
- `literature/assumptions_log.md`: correction row for the 1.5% fact; five confirmed rows from the results; status notes appended to
  four hypotheses; two new open hypotheses (adapter origin of the read-start pattern; effect of missing opposite-strand pairs on
  NCTC scores).

## D3 audit after review (branch `seed-paper-experiments`, 15 Dec 2026)

Review point: error-free simulations had 0 bp closure and 0 bp two-edge error but D3 path errors of 10⁵–10⁶ bp.
- `evaluation/PLAN_offset_validation.md`: Addendum 6 (committed `03c8e72` before any audit number was computed) — the cause read
  from the code (D3 walks through unsupported edges; D1/D2 do not), and five audit items.
- New `evaluation/offset_validation/d3_audit.py` (synthetic, strata, trace, parity). It copies the D3 loop; all 249 runs
  reproduce the committed pooled values exactly.
- New results: `D3_AUDIT.md`, `d3_audit_by_edge_support_{nctc,sim,ecoli,malaria}.csv`, `d3_trace_sim_NCTC74_s1.md`,
  `d3_audit_sim_parity_triangles.csv`.
- `evaluation/results/offset_validation/README.md`: pointer "*[Qualified: D3 audit …]*" with one sentence under the drift
  heading; pointers with all-supported values at the *E. coli* HiFi and Nanopore 5-edge figures and at the malaria drift
  figures; file list extended. Why: anchored D3 values pooled two populations; NCTC CIGAR values unchanged.
- `evaluation/results/offset_validation/per_dataset_results.md`: same pointer under the title.
- Committed tables unchanged.

## Proposed plan: edge truth and retrieval consequence (16 Dec 2026, not approved)

- New `evaluation/PLAN_edge_truth_and_retrieval.md`: one bounded cycle after review (Stage 1 per-edge location truth; Stage 2
  pool composition, oracle displacement, bridges, signal tables; Stage 3 go/no-go thresholds fixed before any result). Why: the
  review asked for one final validation pass with a strict stopping condition. Nothing has been run; one timing test of a 20n
  rerun (NCTC1080 seed 1) was made in a scratch folder.

## Edge-truth cycle, Stage 1 (16 Dec 2026)

- `evaluation/PLAN_edge_truth_and_retrieval.md`: approved with Amendments A1–A4 (written and committed `fdf8fa5` before any run).
  A0 records that the 1,000 bp pair threshold is not confirmed by DALIGNER (default 1,000 or 1,500 bp by version; the benchmark's
  true pair is θ ≥ 0.2) and holds Stage 2 until decided.
- A1: MG1655 GCF_000005845.2 fetched from the NCBI genomes FTP (md5 checked); six *E. coli* sets mapped with minimap2
  (`map-hifi` / `map-ont`, `-c --secondary=yes -N 50 -p 0.5`); all pass the gate (`ecoli_mapping_gate.csv`).
- New `evaluation/offset_validation/stage1_edges.py` (edge verdict; D1/D2/D3 re-split on the committed samples; all reproduction
  checks pass). New results: `STAGE1_EDGES.md`, `stage1_edges_{nctc,sim,ecoli,malaria}.csv`, `stage1_unknown_split.csv`,
  `stage1_sim_parity_triangles.csv`, `ecoli_mapping_gate.csv`.
- `evaluation/results/offset_validation/README.md`: pointer "*[Extended: Stage 1 …]*" under the drift heading. Why: drift is now
  measured on edges at the right location only.
- New `evaluation/offset_validation/stage2_rank20.py`: 20n reruns into `/home/claude/ov/rank20` (definition-independent Stage 2
  input; no Stage 2 number computed).

## Edge-truth cycle, Stage 2 and decision (16 Dec 2026)

- `evaluation/PLAN_edge_truth_and_retrieval.md`: "A0 resolved" (pair truth frozen, committed `700c7e5` before any Stage 2
  number), and Addendum A5. A5 was recorded **after** the Stage 2 numbers: tie order is not random in *E. coli* (reads numbered in
  reference order), so a conservative check against the pool as written is reported beside the frozen C2; the gate is unchanged.
- New `evaluation/offset_validation/stage2_retrieval.py` and `stage2_keytables.py` (per-key step-1 tables for the non-NCTC runs,
  checked against the committed step-1 values). 20n reruns: all 249 complete and checked.
- New results: `STAGE2_RETRIEVAL.md`, `DECISION_NOTE.md`, `stage2_retrieval_{nctc,sim,ecoli,malaria}.csv`.
- Decision under the pre-set rules: C1 and C2 met, C3 not met (diagnostic), graph-drift criterion not met → outcome 1,
  repeat-aware candidate retrieval; the diagnostic line stops.
- `literature/assumptions_log.md`: three confirmed rows added (see there).

## After the decision note (16 Dec 2026)

- `evaluation/results/offset_validation/DECISION_NOTE.md`: pointer "*[Qualified: Addendum 1 …]*" under the outcome heading and a
  dated Addendum 1. Why: review — repeat-aware retrieval is the best-supported direction, not an established contribution;
  qualifications, the benchmark-validity limitation and the four requirements recorded.
- New `literature/PLAN_reading_repeat_aware_retrieval.md` (proposed, not approved): Tier 1 of seven papers, conditional Tier 2
  of four, extraction template, deliverable. DOIs checked against Crossref records; nothing read yet.

## Reading pass and synthesis (16 Dec 2026)

- New `literature/repeat_aware_retrieval_log.md`, one section per paper: §1–7 Tier 1, the Tier 2 decision, §8 Shasta, §9 forward
  citations (LexicMap, multi-context seeds). Why: the approved plan (R1–R5). The DOIs of the four new citing papers were checked
  against Crossref.
- Tier 2: only Shasta was read. Minimizer-space de Bruijn graphs, BLEND and consistent weighted sampling were skipped, because none
  is tied to a gap the log names (the reasons are in the log).
- New `literature/repeat_aware_retrieval_synthesis.md`: a table of the kinds of evidence, the R5 account, and two candidate
  directions (A frequency-aware collection, B consistency of the matched extent), both engineering adaptations. Nothing genuinely
  new is identified as it stands.
- `literature/assumptions_log.md`: the "repeats attract picks" row notes the Shasta analogue; three new open hypotheses.
- No code, retrieval, scoring or threshold changed; no experiments.

## After the synthesis review (16 Dec 2026)

- `literature/repeat_aware_retrieval_synthesis.md`: pointers "*[Narrowed: Addendum 1, item 2.]*" after the order-and-span sentence
  and "*[Status: Addendum 1, item 3.]*" after the complementarity sentence, plus a dated Addendum 1. Why: the review chose neither
  A nor B, made a feature-separation analysis the next action, and narrowed two statements. The synthesis text is otherwise
  unchanged.
- New `evaluation/PLAN_feature_separation.md` (proposed, not approved), committed before any number. No code and no computation.

## Feature-separation analysis (16 Dec 2026)

- `evaluation/PLAN_feature_separation.md`: status line and Amendments S1–S5, committed (`5775147`) before any number. Why: the review
  approved the plan after clarification.
- New `evaluation/offset_validation/sep_features.py` and `summarise_separation.py`. New results: `SEPARATION.md`,
  `separation_{nctc,sim,ecoli,malaria}.csv`, `separation/strata_*.csv.gz`. All runs passed the consistency checks.
- Under the fixed rules: A is a negative result; B is "worth algorithmic development", with five measured qualifications in
  `SEPARATION.md`.
- `literature/assumptions_log.md`: four hypothesis rows updated with these results.
- No retrieval, scoring or threshold changed; no method designed.

## Baseline decomposition, Amendment S6 (16 Dec 2026)

- `SEPARATION.md`: Addendum 1 (decision: A closed, B continues as a feasibility question) and Addendum 2 (S6 results), plus a
  pointer before "What qualifies the B verdict". `PLAN_feature_separation.md`: Amendment S6, committed (`41e7256`) before any S6
  number.
- New `evaluation/offset_validation/sep_baseline.py`, `summarise_baseline.py` and `sep_baseline_{nctc,sim,ecoli,malaria}.csv`.
  All 249 runs reproduce S5.
- Finding: the 0.943 baseline is the matching-mask count; B adds +0.006 AUC over it. `assumptions_log.md`: one confirmed row.
- No retrieval, scoring or threshold changed.

## Count-based retrieval measurement (16 Dec 2026)

- New `evaluation/PLAN_count_retrieval.md`, committed (`34ffe1f`) before any number. It makes three changes to the review's spec:
  - `count_ge` at t = 14 is the matching-mask count, so the four rankings are three plus reported variants;
  - `expdecay` uses the code default, with the leave-one-out choice beside it;
  - the budget is in keys and recall is in pairs, as in Stage 2.
- New `evaluation/offset_validation/count_retrieval.py`, `summarise_count_retrieval.py`, `count_retrieval_{cohort}.csv` and
  `COUNT_RETRIEVAL.md`. All checks pass.
- `assumptions_log.md`: one confirmed row.
- No retrieval, scoring or threshold changed in LexicHash; no reruns.

## Top-k join reading (17 Dec 2026)

- New `literature/topk_join_reading_log.md`, a literature review that commits to no algorithm and no experiment:
  - §0: the exact strand-OR score, and why it does not reduce to a standard overlap join (only bounded by one);
  - §1: Xiao et al. 2009, read in full ([account]);
  - §2: Fagin et al. 2003, a focused read of the assumptions;
  - §3: synthesis.
- Why: the review of 17 Dec. Both DOIs were checked through Crossref.

## Literature phase closed; prefix-filter volume precommitted (17 Dec 2026)

- `literature/topk_join_reading_log.md`: Addendum 1, with pointers at three places.
  - The Fagin conclusion is narrowed: instance optimality relative to TA, within the per-mask sorted-list model, against
    no-wild-guess algorithms. "Gains can only come from (a) or (b)" is withdrawn.
  - The avoided-volume wording is fixed: a collision is avoided when its token is outside **either** prefix.
  - The doubled overlap is marked as a superset score only.
  - The literature phase is closed.
- New `evaluation/PLAN_prefix_filter_volume.md`, committed before any number. Why: the review of 17 Dec.

## Prefix-filter volume measurement (17 Dec 2026)

- New `evaluation/offset_validation/prefix_volume.py`, `prefix_volume_{cohort}.csv` and `PREFIX_VOLUME.md`, under the precommitted
  `PLAN_prefix_filter_volume.md`. All checks pass in 249 runs.
- Result (upper bound): rare-first prefix filtering removes a median 14% of depth-14 volume on NCTC and 25% on *P. falciparum*.
  That leaves 8.5× and 85× MAXY's volume.
- No join implemented; no LexicHash change.
