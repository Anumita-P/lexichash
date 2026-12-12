# Winnowmap and minimap2: how they handle repeats, read in depth (12 Dec 2026)

Reading pass only. No experiments, parameters or retrieval algorithm are proposed here.

**Status labels.**
- [text]: read in the paper's own text (LaTeX source or PDF text).
- [account]: read through a fetch tool's account of the full text. Formulas there were images; check exact numbers against the paper before reuse.
- [code]: read in the implementation; the file and lines are given.
- [doc]: README or man page.
- [derived]: my own reasoning from the cited sources, not stated by the authors.

## 0. Sources and how each was read

| Source | DOI / version | How read |
|---|---|---|
| Jain, Rhie, Zhang, Chu, Walenz, Koren, Phillippy 2020, Winnowmap, Bioinformatics 36 (ISMB suppl.) | [Jain 2020](https://doi.org/10.1093/bioinformatics/btaa435) | [account] of the PMC full text and bioRxiv PDF. Sections 1-6, Lemmas 1-4, Definitions 1-2, Figs 4-5 and the results tables. No supplement found or read |
| Winnowmap v1.0 code (tag v1.0) and current master (v2.x) | github.com/marbl/Winnowmap | [code], [doc] |
| Li 2018, minimap2, Bioinformatics 34:3094 | [Li 2018](https://doi.org/10.1093/bioinformatics/bty191) | [text] from the LaTeX source in the minimap2 repository (`tex/minimap2.tex`), Methods and Discussion. **The supplement (bty191_suppl_data.pdf) was not read:** the fetch service returned a rate limit twice *[now read: Addendum 1, A7]* |
| minimap2 current code, v2.31-r1302 (commit 9bbf994, 29 Nov 2026) | github.com/lh3/minimap2 | [code], [doc] (man page `minimap2.1`) |
| Li 2021, New strategies to improve minimap2 alignment accuracy, Bioinformatics 37:4572 | [Li 2021](https://doi.org/10.1093/bioinformatics/btab705) | [text] from `tex/mm2-update.tex`, the whole of this short paper. Needed because it documents the paper-to-code changes |
| Li 2016, minimap and miniasm, Bioinformatics 32:2103 | [Li 2016](https://doi.org/10.1093/bioinformatics/btw152) | [text] (arXiv 1512.01801), read earlier in this project. Used for indexing and the overhang rule |
| Jain et al. 2022, Winnowmap2, Nature Methods | [Jain 2022](https://doi.org/10.1038/s41592-022-01457-8) (not read in full) | Not read; cited only as the source the v2 code and Li 2021 refer to *[now read: Addendum 1, A11]* |

## 1. Winnowmap (Jain et al. 2020)

### 1.1 Selection algorithm, step by step

1. **Weight set S.** Count k-mers in the reference. S is the set of k-mers with frequency above a cutoff: 1024 by default. Meryl does the counting, about 3 min for human. With k = 19 this gives |S| = 62,114. [account] §4; [doc] v1.0 README `computeHighFreqKmers 19 1 1024`.
2. **Order.** Each k-mer i gets weight μ(i): a down-weight ν = 1/8 if i is in S, otherwise 1. Definition 2 asks for a random order in which, for any set X of k-mers, P(i is the minimum of X) = μ(i) / Σ_{j∈X} μ(j). [account] Definition 2.
   - Implementation, v1.0 `sketch.c` L70-90 `applyWeight` [code]:
     - x = murmur64(k-mer) / UINT64_MAX, a number in [0, 1];
     - the order value is −x, or −x^8 for a down-weighted k-mer; the smallest order wins.
   - The smallest order is the largest x^{1/μ}. That is the Efraimidis-Spirakis key for weighted sampling, so a k-mer is the minimum of a set of distinct k-mers with probability μ(i)/Σμ: exactly Definition 2, with a hash standing in for randomness [derived]. *[Qualified: Addendum 1, A1.]* The code comment says the idea came from Chum et al.'s min-hash with tf-idf weighting.
3. **Membership test.** Membership in S is a 1-bit array of 2^26 bits filled through one hash (`minimap.h` L72; `index.c` L390-400; the code asserts |S| ≤ 500,000) [code].
   - It has false positives: a k-mer outside S can be down-weighted. With |S| = 62,114, about 0.09% of the bits are set (62,114 / 2^26, ignoring collisions) [derived].
   - The same array is used when sketching both the reference (`index.c` L359, L467) and the query (`map.c` L70). Every sequence therefore sees the same order [code]. *[Qualified: Addendum 1, A2.]*
4. **Robust winnowing (Definition 1).** Slide a window of w consecutive k-mers and pick the minimum by the order.
   - On a tie, keep the previous window's minimizer if it is still in the window; otherwise take the rightmost minimum. [account] Definition 1.
   - In v1.0 `mm_sketch`, a new minimum is taken only on a strict `<`, and a rescan uses `>=`, which keeps the rightmost [code].
5. **Rest of the pipeline.** Index the minimizers, collect anchors, chain and align with minimap2's routines unchanged. [doc] v1.0 README: "borrows minimap2's highly efficient anchor chaining and gapped alignment routines".

### 1.2 How the weights act on selection, mathematically

- By Definition 2, a window of w distinct k-mers, f of them in S, selects a k-mer in S with probability νf / (νf + w − f) [derived].
  - Example: w = 50, f = 49, ν = 1/8. The single k-mer outside S is selected with probability 1/(1 + 49/8) = 8/57 ≈ 0.14.
  - So weighting is a probabilistic preference, not an exclusion. A unique k-mer next to many frequent ones is usually *not* selected [derived].
- Equal weights within a window give back the ordinary random minimizer [derived from Definition 2].
- Lemma 3 (density) [account]:
  - worst case about 1, best case 1/w;
  - equal weights give 2/(w + 1), the known random-minimizer density.
  - So weighting can raise density in windows where weights alternate. The paper bounds the range and does not give a typical-case figure; Fig. 4 is the empirical answer (§1.6).

### 1.3 The conservation guarantee, and what it does not say

- **Statement.** Lemma 1 part 5: with an ordinary order, two sequences that share a substring of length w + k − 1 share a minimizer. Lemma 4 part 2 extends this to the weighted order ("at least one minimizer of the same order"). [account] The account I read did not show the proof.
- **Conditions** [derived from Definitions 1-2 and the code]:
  - **Exact shared substring.** The shared substring must be exact and at least w + k − 1 long: 68 bases at k = 19, w = 50; 64 at k = 15, w = 50; 24 for minimap2's map-ont default k = 15, w = 10. Raising w lengthens the exact match needed.
  - **Same order for both sequences.** Both sequences must use the same order. They do, because the hash and the array of S are global. Bloom false positives change the order but not this. *[Qualified: Addendum 1, A2.]*
  - **"Same order" is weaker than "same k-mer at the same position".** Robust winnowing breaks ties using the previous window, so a shared window can select different copies of a tied k-mer. Distinct k-mers that collide in the hash also tie. Since anchors are looked up by hash, a tie still yields an anchor.
- **What it is about.** It concerns **shared substrings → a shared sampled seed**, i.e. sketch conservation. It does not concern candidate retrieval or final mapping sensitivity [derived]:
  - A shared minimizer gives an anchor only if nothing filters the seed out. v1.0 has no occurrence filter (§1.5). The current v2 code has one (`mid_occ` = 5000), so in v2 the guarantee no longer carries over to retrieval for seeds that occur 5000 times or more. *[Reworded and checked in code: Addendum 1, A5.]*
  - A mapping still needs at least `min_cnt` anchors chained above `min_chain_score` within the band (§2.3). One conserved minimizer is not enough.
  - Noisy reads rarely share exact 64-68 base substrings with the reference at every place. Sensitivity on CLR/ONT therefore rests on how many shorter exact matches happen to be sampled, which is statistical. The lemma does not cover it.

### 1.4 A region made mostly of frequent k-mers [derived from Definition 2 and Lemma 3, unless marked]

- If every k-mer in a window is in S, the weights are equal. Selection is then the ordinary random minimizer among frequent k-mers, at density about 2/(w + 1).
- So such a region keeps sampled seeds, where masking would leave it empty. Fig. 4 shows the density of Winnowmap's sampled minimizers staying near uniform along chrX, including the centromere [account].
- Each such seed is frequent by definition. Its index list holds up to its number of positions in the reference where it is a minimizer, which is at most its k-mer count: above 1024 for k-mers in S.

### 1.5 Are occurrences or candidate pairs bounded?

- **v1.0: no.**
  - `mid_occ_frac` = 0, commented "no masking". `mm_idx_cal_max_occ` then returns INT32_MAX, so no occurrence cutoff applies in map-pb or map-ont [code].
  - Anchors per query are bounded only by the sum of the index list lengths of its minimizers [derived].
- **Current v2.x: yes, by a fixed cutoff.**
  - `mid_occ` = 5000 by default; `collect_matches` skips minimizers with count ≥ max_occ [code].
  - **Discrepancy:** the v1.0 paper and README describe Winnowmap as avoiding masking, but v2 masks seeds that occur 5000 times or more. Winnowmap2 [Jain 2022](https://doi.org/10.1038/s41592-022-01457-8) (not read in full) is presumably where this changed; I did not check.
- **Second discrepancy:** the current README builds S from the "top 0.02% most frequent" k-mers (`meryl print greater-than distinct=0.9998`), not from the paper's cutoff of 1024 [doc].

### 1.6 Runtime, memory and what the experiments establish [account, §5 unless marked]

- **Defaults.** k ≈ 15 for ONT and 19 for PacBio. Winnowmap uses w = 50 and minimap2 w = 10.
- **Error rates.**
  - D1 (human chrX, per the README): mapping error 0.14% for minimap2 vs 0.06% for Winnowmap.
  - D2: 1.85% vs 1.81%. *(Order of the pair as in my notes; check.)*
  - X centromere (3.1 Mb): 3.6% vs 0% [doc + account].
  - The account also gives minimap2 at w = 25 and w = 50 as 14.5% and 34.7%: minimap2's accuracy falls sharply as sampling gets sparser, and Winnowmap's does not.
- **Time and memory at the defaults.**
  - D1: 34.8 s, 2.9 GB vs 26.5 s, 5.9 GB.
  - D2: 92.2 s, 7.3 GB vs 70.3 s, 11.1 GB.
  - I read these as Winnowmap (w = 50, sparser index, less memory) against minimap2 (w = 10). The assignment is by my notes; check against the table.
- **Winnowmap at minimap2's w = 10** is much slower and larger: D2 1292.6 s and 91.2 GB; D3 2901 s against 6.7 s.
  - [derived] This fits §1.5: with no cutoff, frequent seeds bring all their occurrences, and denser sampling makes this worse.
  - The competitive runtime at w = 50 is therefore an empirical result tied to w. It is not a bound.
- **Ablation.** Fig. 5: both robust winnowing and weighting are needed for the gain. The account did not give me the metric precisely; check.
- **What is established.**
  - Empirical: better mapping accuracy in repeat-rich human sequence (chrX, centromere) for read-to-reference mapping, with competitive cost at w = 50.
  - Not tested: read-to-read overlapping. §6 lists it as future work, with better weights and density bounds.

### 1.7 Kept apart

| Kind | Items |
|---|---|
| Theory | Definitions 1-2; Lemma 1.5 and Lemma 4.2 (shared substring of length w + k − 1 gives a shared minimizer of the same order); Lemma 3 density range |
| Empirical | Fig. 4 near-uniform density; accuracy, time and memory in §5; Fig. 5 ablation |
| Heuristic or choice | ν = 1/8; cutoff 1024 (paper) or top 0.02% (current README); w = 50; Bloom membership test; v2 `mid_occ` 5000 |

## 2. minimap2 (Li 2018, with the code)

### 2.1 Index and filtering

- **Index.** Reference minimizers go into a hash table: key = minimizer hash, value = list of positions [text] Methods intro, tex L89-92. Indexing and seeding follow minimap [text] L100-101; [Li 2016](https://doi.org/10.1093/bioinformatics/btw152) Algorithms 1-4.
- **The paper has no occurrence threshold.** Its only statement on repeats at this stage is the Discussion: "we can afford to skip highly repetitive seeds without affecting the final accuracy" (tex L707-708) [text]. The thresholds exist in the code and the man page only.
- **`-f` (default 2e-4) is global over the index** *[the threshold is data-dependent; and -f is in the 2018 supplement: Addendum 1, A3, A7]* [code] `index.c` `mm_idx_cal_max_occ`; `options.c` `mm_mapopt_update`.
  - The threshold is the (1 − f) quantile, plus 1, of the occurrence counts of *distinct* minimizers in the loaded index.
  - It is clamped to `-U` [10, 1e6] [doc] man L149-157.
  - `-f INT` sets the count directly.
  - It is computed once per index part (`main.c` L467, inside the index loop). With a split index (`-I`) it is per part [derived from code].
  - In all-vs-all overlap, the index is the read set itself, so the threshold is a cutoff over the whole dataset [derived].
- **`--q-occ-frac` (0.01) is query-specific** [code] `seed.c` `mm_seed_mz_flt`; [doc] man L159-163. A query minimizer is dropped if its count *within the query* exceeds both `mid_occ` and 1% of the query's minimizers.
- **`-e` (`occ_dist` 500) rescues frequent seeds** [code] `mm_seed_select`; [doc].
  - Within a run of frequent seeds, it keeps about span/500 of the lowest-occurrence ones, up to `max_max_occ` = 4095 occurrences.
  - Li 2021 §"Rescuing high-occurrence k-mers" [text] explains why it was added in v2.22: reads with few or no low-occurrence minimizers failed to chain, which Jain et al. had observed.
  - **Discrepancy with Li 2018's Discussion claim**, which later work found does not hold in highly repetitive regions.
  - **The ava presets set `occ_dist` = 0** (`options.c` L102, L110), so in read overlapping, frequent seeds above `mid_occ` are simply dropped [code].
- **Bound on anchors** [derived from code]: with the cutoff, each retained query minimizer contributes fewer than `mid_occ` anchors. Anchors per query are therefore at most (number of query minimizers) × `mid_occ`. *[Narrowed: Addendum 1, A3.]*

### 2.2 Anchors

An anchor (x, y, w) says that reference [x − w + 1, x] matches query [y − w + 1, y] (tex L108-110) [text].

Anchors are sorted by reference position within each target and strand. Minimap had clustered them on the diagonal i − i′ (or i + i′ on the reverse strand) within a band of width ε (500); Li 2016 §2.2.4 [text].

In ava mode:
- `MM_F_NO_DIAG` drops a read's anchors against itself on the diagonal;
- `MM_F_NO_DUAL` maps each pair once (skip if the query name sorts after the target name);

both in `map.c` L81-90 [code].

### 2.3 Chaining DP, its cost, and the predecessor heuristic

**Recurrence** (tex Eq. 1-2, L111-132) [text]:

f(i) = max{ max_{i>j≥1} [ f(j) + α(j,i) − β(j,i) ], w_i }

- α(j,i) = min{ min{y_i − y_j, x_i − x_j}, w_i } is the number of new matching bases.
- β(j,i) = γ_c((y_i − y_j) − (x_i − x_j)), or ∞ if y_j ≥ y_i or max{y_i − y_j, x_i − x_j} > G.
- γ_c(l) = 0.01·w̄·|l| + 0.5·log2|l| for l ≠ 0, and 0 for l = 0.
- Computed directly, this costs O(N²) and is exact for this score.

**Paper heuristic** (tex L134-143) [text]:
- Scan j from i − 1 back, and stop after h iterations without improvement.
- This gives O(hN) on average; with h = 50 "we can almost always find the optimal chain".
- This is an empirical claim with no bound. Once the scan stops early, optimality is no longer guaranteed.
- Li 2021 [text] says the early exit can break chains around copy-number changes in segmental duplications.

**Current code differs** (`lchain.c` `mg_lchain_dp`, `comput_sc`) [code]:
- **Predecessor window.** Only anchors on the same target within `max_dist_x` are candidates, and at most the last `max_chain_iter` = 5000 of them.
- **Exit rule.** The scan stops when `n_skip` exceeds `max_chain_skip` = 25. `n_skip` counts candidates that did not improve f(i) and are already the best predecessor of an anchor seen earlier in this scan (`t[j] == i`); each improvement takes one off.
- **Extra candidate.** After the scan, the anchor with the highest f in range (`max_ii`) is also tried.
- **Score.**
  - The score is min(span, gap) minus a gap penalty: 0.8·0.01·k·|dd| + 0.5·log2(|dd| + 1), where dd is the diagonal difference, plus a skip term whose scale is 0 by default.
  - A predecessor is rejected if dd > bw (band), dq > max_dist_x, or dr = 0.
- **Discrepancy:** the paper uses w̄ (average seed length), a coefficient of 0.01 and log2|l|. The code uses k, 0.8 × 0.01 and log2(|dd| + 1), and adds a band and a skip term.
- **Worst-case cost** is O(N · `max_chain_iter`) per target and strand [derived]. *[Framing corrected: Addendum 1, A4; the 2018 rule: A7.]*

**Other variants in the code:**
- An RMQ chainer (`--rmq`, the minigraph algorithm, Li 2021 §"Aligning through longer INDELs") is used in the asm presets and for re-chaining. I did not read the minigraph paper, so I make no claim about its exactness.
- An `--adaptive` mode in recent code (`map.c` L276-330) removes small anchor clusters and shrinks `max_iter`/`skip` when there is much noise. It appears in no paper I read.

**Backtracking** (tex L145-152) [text]: take anchors in decreasing f and follow P(·) until reaching a used anchor. Each anchor ends up in at most one chain.

### 2.4 Primary and secondary chains, and mapQ (tex L154-177) [text]

- **Primary and secondary.** Take chains from best to worst. A chain that overlaps a chain already in Q by at least 50% of the shorter chain, on the query, is secondary to it; otherwise it joins Q.
  - The paper says chains overlap "due to repeats in the reference".
- **mapQ.** mapQ = 40·(1 − f2/f1)·min{1, m/10}·ln f1, where f2 is the best secondary score and m the number of anchors in the primary chain.
- **In ava mode (`MM_F_ALL_CHAINS`), primary/secondary selection is skipped** (`map.c` L208, L219, L586) [code]. Every chain at or above `min_chain_score` = 100 (with at least `min_cnt` = 3 anchors) is reported. So in read overlapping, repeat-induced chains between two reads are not removed at this stage [derived].
- **Miniasm stage.** Miniasm then classifies each mapping. If the overhang exceeds min(1000, 0.8 × mapping length), the mapping is an internal match and is dropped, which is what removes most repeat-only read pairs from assembly. Li 2016 Algorithm 5 [text].

### 2.5 Repeats and overlap detection [text unless marked]

- Repeats cause overlapping candidate chains (§2.4) and misplaced anchors at chain ends. A filter removes the latter before alignment (tex L387-395).
- Li 2016's Discussion says miniasm was not tested on repeat-rich genomes, and that one would "need to filter repetitive hits" there.
- No experiment in Li 2018 on overlap detection in repeat-rich genomes was in the text I read. The supplement may have one (not read).

### 2.6 What reduces candidate generation and what only resolves candidates [derived from the code locations above]

| Before anchors exist (reduces generation) | After anchors exist (resolves or filters) |
|---|---|
| minimizer sampling (k, w, HPC) | chaining DP: band bw, gap G, `min_cnt`, `min_chain_score` |
| `-f` global cutoff and `-U` clamp | predecessor heuristics (reduce chaining *time* only) |
| `--q-occ-frac` query cutoff | backtracking, one chain per anchor |
| `max_max_occ` | primary/secondary and mapQ (skipped in ava) |
| NO_DIAG / NO_DUAL (drop self anchors and one of each pair's two orders) | misplaced-anchor filter, alignment |
| `-e` rescue *adds* candidates (off in ava) | `--adaptive` cluster pruning (chaining input) |

Winnowmap's weighting belongs in the left column: it makes frequent seeds less likely to be selected. v1.0 puts no cap on them.

## 3. Paper and implementation discrepancies

1. **Winnowmap masking.** The v1.0 paper and code have no occurrence cap. Current v2 code has `mid_occ` = 5000.
2. **Winnowmap weight set.** The paper and the v1.0 README use a frequency above 1024. The current README uses the top 0.02% of distinct k-mers.
3. **Winnowmap membership test.** The paper describes membership in S. The code uses a 1-bit, single-hash Bloom array with false positives, used identically on both sides, so the guarantee is unaffected.
4. *[Revised: Addendum 1, A7.]* **minimap2 predecessor heuristic.** The paper has h = 50 iterations without improvement. The code has `max_chain_skip` 25 with its own skip rule, `max_chain_iter` 5000, an extra best-in-range candidate, and an RMQ option.
5. **minimap2 gap cost.** The paper uses 0.01·w̄·|l| + 0.5·log2|l|. The code uses 0.8·0.01·k·|dd| + 0.5·log2(|dd| + 1), with a band test and a skip term.
6. *[Revised: Addendum 1, A7.]* **minimap2 occurrence thresholds.** They are absent from the paper and present in the code: `-f` 2e-4 global, `-U`, `--q-occ-frac`, and `-e` added in v2.22.
7. **minimap2 Discussion vs later finding.** The claim that skipping repetitive seeds does not affect accuracy is contradicted by Li 2021's own account of mapping failures in highly repetitive regions.

## 4. LexicHash comparison (analysis only)

Facts about LexicHash used here come from the code and `candidate_retrieval_log.md`.

**Not assumed: that minimizer conservation implies candidate recall.** Even in Winnowmap the steps are separate:
- shared substring → shared minimizer (lemma);
- → anchor (only if not filtered);
- → chain (enough anchors, score, band);
- → reported.

In LexicHash the matching chain of steps is:
- shared substring → per-mask match length y;
- → a sighting at a level of at least `min_k`;
- → **membership in the budget pool**, the exact top T by max-y (G1).

G1 is a statement about the collection score, not about truth. A guarantee at the first step says nothing about the last.

1. **Winnowmap ideas for mask order or prefix groups.**
   - What carries over is the *idea* of changing which position a sketch samples, so that frequent content is sampled less often. LexicHash's sampled position per mask is the lexicographically smallest masked suffix, read to 32 bases.
   - Winnowmap's mechanism is a scalar order per k-mer (a weighted hash key). LexicHash's grade is the length of the common prefix of two such minimal suffixes, so its meaning comes from the lexicographic order itself.
   - Whether a weighted lexicographic rule keeps what LexicHash's own analysis says a match length means is **not established**. I have not checked whether that analysis carries over. Winnowmap gives no help, since its lemmas are about window minimizers, not prefix lengths.
   - Prefix groups are formed by rows sharing d bases. Winnowmap has nothing that acts on groups; the nearest analogue is minimap2's per-seed occurrence cutoff, i.e. group size.
2. **Can frequency weighting keep the sketch definition exact?**
   - **Weighting inside the sketch** changes the definition: the sketch becomes a function of the sequence *and* of a table computed from the whole dataset, as Winnowmap's S comes from the reference. It stays deterministic and identical for identical content if every row uses one table (as in Winnowmap), so a conservation-type property could survive. But it is a different sketch, and the current C++ output would no longer be the reference specification.
   - In all-vs-all, a frequency in reads mixes coverage with repeat copy number [derived].
   - **Weighting at retrieval** (group size or prefix frequency in the score) leaves the sketch exact. Exact top-T then needs the new score to be monotone in per-mask grades *and* sorted access in decreasing grade order. A grade that depends on group size breaks the equivalence between "deeper level" and "higher grade" that the threshold-algorithm mapping uses. Section 3.5 of `candidate_retrieval_log.md` shows that visiting nodes in decreasing weighted grade restores exactness, but only for the weighted score.
   - **Filtering large groups** (the `-f` analogue) keeps the sketch exact but drops pairs before scoring. G1-G3 then hold only over the filtered set.
3. **What chaining would allow if selected positions were kept.**
   - The sketch output today has 500 values per row and no positions (`sketches.txt`).
   - With positions, each mask where a pair matches gives an anchor (p_i, p_j, y), with y up to 32. That is at most m = 500 anchors per pair, so exact O(N²) chaining is at most 124,750 predecessor evaluations per candidate pair [derived]. *[Convention stated and wording corrected: Addendum 1, A6.]*
   - Anchors from different masks can repeat the same position (one suffix can be minimal under several masks), and they have variable length, unlike minimap2's fixed-k anchors.
   - Chaining works on pairs already in the pool. It can re-rank or filter them but cannot raise recall above the pool's own recall [derived].
4. **Can positional consistency separate genuine overlaps from repeat-driven groups?** *[Extended: Addendum 1, A8.]*
   - Partly [derived]. For a genuine overlap, matched positions should keep p_i − p_j roughly constant, or p_i + p_j on the reverse strand (the minimap diagonal, Li 2016 §2.2.4), up to indel drift inside a band.
   - Matches spread over many copies of a repeat give inconsistent diagonals, so consistency would separate those.
   - **It would not separate** two non-overlapping reads that share one long repeat copy. Its matches are colinear too. minimap2 does not separate this case by chaining either: miniasm's overhang test does (Li 2016 Algorithm 5).
   - The P. falciparum groups classed as repeat-like in batch 45 were not tested for either property.
   - The minimal suffix under a mask can lie outside the overlap region, so many masks give no anchor even for true pairs.
5. **What reduces the pairs generated, and what reduces only downstream work or false positives.**
   - **Generation:** sampling choices, per-seed occurrence cutoffs, weighting that lowers the chance of sampling frequent content, and dropping self or duplicate pairs. LexicHash already does the last one (min/max key, read and own reverse complement skipped).
   - **Downstream only:** chaining, band and gap limits, chain-score and anchor-count thresholds, primary/secondary selection, mapQ, the overhang classification.
   - LexicHash's budget T caps pairs globally. minimap2's cutoff caps them per seed. Winnowmap v1.0 caps neither.
6. **Which guarantees survive.**
   - **Survive:**
     - G1-G3 survive any change made after the pool is formed (chaining, positional checks), because those do not touch which sightings are emitted. *[Corrected: Addendum 1, A9.]*
     - A Winnowmap-style conservation property can survive a dataset-wide weight table that every row uses.
   - **Lost or changed:**
     - G1-G3 become statements about a filtered set under any group or seed filter.
     - Under weighting inside the sketch, the current analysis of match length (and byte identity with the current C++ output) is lost until it is redone.
     - minimap2's optimal-chain property is lost under the predecessor heuristics, empirically "almost always" kept.
     - Winnowmap's retrieval of conserved seeds is lost for seeds over `mid_occ` in v2.

## 5. Side by side

| | Winnowmap (2020 paper, v1.0 code) | minimap2 (2018 paper, current code) |
|---|---|---|
| Seeds | (w, k) minimizers under a weighted order; robust winnowing | (w, k) minimizers, ordinary hash order |
| Repeats handled by | down-weighting k-mers in S (ν = 1/8) at sampling time | dropping seeds over an occurrence threshold at lookup (`-f` global, `--q-occ-frac` query); `-e` rescue for mapping, off in ava |
| Occurrence cap | none in v1.0; 5000 in v2 | yes, from `-f` (top 0.02% of distinct minimizers), clamped [10, 1e6] |
| Bound on anchors | none in v1.0 | at most query minimizers × `mid_occ` [derived] |
| Guarantee | shared exact substring of length w + k − 1 gives a shared minimizer of the same order (Lemmas 1.5 and 4.2); sketch level only | none stated for seeds; chaining exact at O(N²), heuristic "almost always" optimal |
| Chaining | minimap2's, unchanged | DP of Eq. 1-2; code uses its own skip/iteration limits and an RMQ option |
| Repeat resolution after seeding | as minimap2 | primary/secondary (50% query overlap), mapQ; in ava all chains kept, overhang test in miniasm |
| Density | near-uniform (Fig. 4); Lemma 3 range 1/w to about 1 | 2/(w + 1) before filtering; gaps where seeds are filtered |
| Cost | at w = 50, a little slower and less memory than minimap2 at w = 10; very costly at w = 10 | baseline |
| Evaluated on | read-to-reference mapping, human chrX and centromere | mapping, splicing, overlap (overlap not in repeat-rich genomes, as far as I read) |
| Overlap of reads | future work (§6) | ava presets; not evaluated on repeat-rich genomes in the text read |

## 6. Unresolved questions for LexicHash *[Reprioritised: Addendum 1, A10.]*

1. Does LexicHash's analysis of what a per-mask match length means still hold under any position-sampling rule other than the lexicographic minimum? This is not checked.
2. In the P. falciparum large groups, are the matched positions of a pair colinear, as one shared repeat copy would make them, or scattered, as many copies would? Batch 45 recorded neither.
3. Do the LexicHash sketch's selected suffixes for a true overlap pair fall inside the overlap region in most masks? This bounds how much any positional check could use.
4. Is group size at a level a fair stand-in for the frequency that Winnowmap's S and minimap2's `-f` use? With reads as the "reference", it mixes coverage and copy number.
5. What do minimap2's supplement and the Winnowmap2 paper add on overlap or repeat evaluation? Neither has been read (supplement: rate limit; Winnowmap2: not attempted).
6. For the batch 45 baselines, which minimap2 version and preset produced the P. falciparum truth, and so which of the thresholds in §2.1 shaped it?

## Addendum 1 (12 Dec 2026, after review; version 2 of this log)

The text above is left as written; each statement below corrects or qualifies the one marked there.

**A1. Weighted order: a model, and a deterministic stand-in for it.**
- Definition 2 is a probability distribution over orders. The conservation lemma is a deterministic property, given one fixed order and one winnowing convention shared by both sequences. These are two kinds of statement.
- The v1.0 code does not sample from the distribution. It fixes one order through a finite hash: a deterministic pseudorandom approximation to it.
- So numbers such as 8/57 are probabilities under the random-order model, i.e. what one expects over many windows if the hash values behave like independent uniforms. For a given window the outcome is fixed.
- Weighting changes how likely a seed is to be selected. It does not ensure that unique sequence is selected in any window, and the lemma does not say it is.

**A2. Bloom false positives: consistent order, changed sampling.**
- The guarantee is a statement about consistency of the order. A false positive down-weights a k-mer, but that k-mer gets the same weight wherever it occurs, so the shared-order argument holds.
- That does not mean the filter has no effect. False positives (about 0.09% of other k-mers at |S| = 62,114) down-weight extra k-mers, which can change density and which seeds are sampled. I have no measurement of the effect, and found none in the text I read.

**A3. The minimap2 anchor bound, narrowed.**
- **`-f` is a fraction, not a fixed count.** It means "ignore top FLOAT fraction of most frequent minimizers", per the man page (2018 and current). The count that results depends on the data: the quantile is over distinct minimizers of the loaded index, then clamped by `-U` (current code).
- **What the bound is.** "Survivors × `mid_occ`" is a simplified upper bound per query, per index part, under a fixed occurrence cutoff, in the ava configuration (`occ_dist` = 0). Here survivors are the query minimizers left after `--q-occ-frac`.
- **What it leaves out:**
  - With a split index, each part has its own `mid_occ` and anchors add up over parts.
  - With `-e` on (mapping presets), rescued seeds can have up to `max_max_occ` = 4095 occurrences, so the bound becomes max(`mid_occ`, 4095).
  - The short-read path re-collects seeds with `max_occ`.
- It is not a bound on the full overlap pipeline's work.

**A4. Chaining: objective vs search.** *[Three categories kept apart: Addendum 2, B5.]*
- Eq. 1-2 of the paper define a scoring objective.
- The current code is a more elaborate approximate search for high-scoring chains under a revised score (`comput_sc`: k-based gap cost, a band, a skip term). Its parts are the predecessor window, the skip rule, the extra best-in-range candidate, the band and the RMQ alternative.
- It is not the paper's DP with one early-stop constant swapped for another.

**A5. Winnowmap v2 occurrence filter, worded by evidence.** *[Version history: Addendum 2, B4.]*
- **Statement.** The v2 implementation has an occurrence-filtering stage that can remove highly frequent minimizers from anchor generation. For seeds it removes, the conservation argument does not guarantee an anchor.
- **Checked in the current code, not run** [code]:
  - `mid_occ` = 5000 is set in `mm_mapopt_init` (`options.c` L19). No preset overrides it. Only a user `-f` fraction (`main.c` L276) or `--min-occ-floor` changes it.
  - `max_occ` stays 0 (memset), so the second collection with a higher cap (`map.c` L391-410) does not run by default.
  - Both seeding paths, standard and SV-aware/MCAS (`map.c` L363, L535), pass `mid_occ`. `collect_matches` skips minimizers with count ≥ that cap (L111).
  - So a default run would skip every minimizer with 5000 or more index occurrences. A run with other options may not.
- The Winnowmap2 paper's text (A11) does not mention this cutoff. The discrepancy is documented in code only; its supplement was not read.

**A6. Positions: the convention, and anchor length.**
- The figure of at most 500 anchors per pair assumes one observation per mask per strand-labelled pair: the row pairing that gives the grade, as grades are defined in `candidate_retrieval_log.md` §9.
- Keeping both row pairings gives up to two per mask: 1000 per pair, and 499,500 exact-chaining evaluations.
- Wording correction: "variable prefix-match lengths, unlike ordinary fixed-k minimizer matches; homopolymer-compressed minimizers (used by ava-pb) can themselves have variable genomic spans". The code stores each anchor's query span (`lchain.c` `comput_sc`, `q_span`).

**A7. minimap2 supplement, now read.** `bty191_suppl_data.pdf`, 6 pages, is the man page of minimap2 2.9-r746 (15 March 2018) [text]. It contains no experiments. Findings:
- **Occurrence filter at the paper's time.**
  - `-f` default 0.0002 already existed, as did `--min-occ-floor` (100 in the asm presets).
  - So the global, data-dependent cutoff was documented at publication, in the supplement, not the main text.
  - Discrepancy 6 is revised: `-f` is in the supplement; `-U` (r1034), `--q-occ-frac` (r1105) and `-e` (v2.22) came later.
- **Chain skipping.**
  - `--max-chain-skip` defaulted to 50, described as exiting "the inner loop if it repeatedly sees seeds already on chains". The ava presets already used 25.
  - So the paper's h = 50 is this option's default. But the paper describes a different stopping rule: no better score within h iterations.
  - Discrepancy 4 is revised: the paper's text and its own supplement describe different rules. Today the default is 25 everywhere, and `--max-chain-iter` 5000 (absent in 2.9) caps the predecessors scanned.
- **ava presets in 2018.**
  - `-X` = `-DP --dual=no --no-long-join`, where `-P` retains all chains and sets no primary; `-p` and `-N` have no effect with `-X`. This confirms §2.4 for 2018.
  - ava-pb: `-Hk19 -Xw5 -m100 -g10000 --max-chain-skip 25`. ava-ont: `-k15 -Xw5 -m100 -g10000 --max-chain-skip 25`.
  - Bandwidth `-r` was 500. Current ava-ont sets 2000 (code), a change since 2018. I did not check whether current ava presets still set `-g` 10000.
- **Multi-part index.** `-I` 4G; "mapping quality is incorrect given a multi-part index", consistent with the per-part threshold.
- **Overlap in repeat-rich genomes.** The supplement does not evaluate it, so unresolved question 5 is closed for this source.

**A8. What chaining can and cannot tell apart (extends §4.4).** *[Colinearity vs overlap validation: Addendum 2, B3.]*

| Pair type | Expected positional pattern | Can chaining distinguish it? |
|---|---|---|
| Genuine overlap | consistent diagonal, with indel drift | usually supports it |
| Non-overlapping reads sharing one long repeat copy | can also give a consistent diagonal | not necessarily: the key counterexample |
| Reads matching different copies of a repeat | several or inconsistent diagonals | potentially |

- Chaining is evidence of colinearity, not proof of an overlap.
- In LexicHash the observed position per mask is set by a global lexicographic minimum, not by where the overlap is. Even a genuine pair may give many observations outside the overlap, or no shared positional evidence.
- This is now a central open question (A10), not an obvious next extension.

**A9. G1-G3 after downstream filtering (corrects §4.6).**
- **What survives.** Filtering after retrieval (chaining, positional checks) leaves the certificate for the original pool true.
- **What does not follow.** It gives no exact top-T over the pairs that pass the filter. Suppose a certified pool member is rejected: the pair ranked T + 1, never retrieved, might have passed.
- **What would be needed.** To claim exact top-T after filtering, the criterion must be part of the retrieval formulation, or certified separately.

**A10. Unresolved questions, reprioritised.** Central:
1. What dominates the large P. falciparum groups? Possibilities: several copies of repetitive sequence; genuine overlaps missing from the minimap2-based truth; chance or systematic prefix collisions; a mixture.
2. Positional evidence: for true pairs, do selected suffixes fall inside the overlap? Are matched positions in the large groups colinear (one shared copy) or scattered (many copies)? This merges old questions 2 and 3.

Then old 1 (match-length meaning under another sampling rule) and old 4 (group size vs frequency). For old 4: minimap2's statistic counts minimizer occurrences in the index, while prefix-group sizes count rows whose mask-specific selected suffixes share a prefix. The two are related but not interchangeable. Old 5 is closed (A7, A11); old 6 stands.

**A11. Winnowmap2 [Jain 2022](https://doi.org/10.1038/s41592-022-01457-8), read in full** [text]: the PubMed Central author manuscript through the PubMed connector, Introduction, Results, Discussion and Methods. Supplementary Note S1 (the complexity proof) and the supplementary tables and figures were not read.
- **Seeding** "reuses Winnowmap's weighted minimizer sampling". The text mentions no occurrence cutoff (Results, overview).
- **MCAS (Methods).**
  - Alignment confidence: the best end-to-end alignment of a substring is confident if the second-best alignment sharing no matched positions scores below τ·opt.
  - MCAS(i) is the shortest read substring starting at i with a confident alignment.
  - Exact computation is O(|Q||R|) time and O(|R|) space (Note S1, not read). *[Exact vs heuristic cost: Addendum 2, B6.]*
  - Heuristics: start positions every 1000 bp (HiFi) or 2000 bp (ONT); the substring grows exponentially; maximum length 8 kb (HiFi) or 16 kb (ONT); confidence approximated by minimap2's mapQ with cutoff 5.
  - The anchors of all MCAS chains are pooled and re-chained. If no MCAS is found, it falls back to minimap2.
  - Two 100%-identical repeat copies give no MCAS. *[Qualified: Addendum 2, B2.]*
- *[Rescoped: Addendum 2, B1.]* **What it is** [derived]: a resolution step after candidates exist. It chooses among copies of a repeat in one reference to reduce allelic bias. It does not reduce candidate generation, and it needs alignment to a reference.
- **Evaluation.** SV calling on simulated T2T chr8 and chrX, GIAB HG002, and HG004/HG007. Repeating the 2020 benchmark, incorrectly mapped reads were 0.03% (Winnowmap2) vs 0.15% (minimap2 v2.18) on T2T chrX, and 2.0% vs 1.9% on GRCh38. No all-vs-all overlap evaluation.
- **For LexicHash** [derived]:
  - All-vs-all has no single reference, so the best vs second-best idea does not carry over directly.
  - The limit that identical copies give no MCAS matches the single-shared-copy case in A8: sequence alone cannot separate truly identical copies.

**A12. What this pass establishes (revised summary).**
1. Winnowmap is not a ready-made answer to the large-group problem. It changes seed-selection probabilities and keeps a conservation property for long exact shared substrings. Both papers evaluate read-to-reference mapping, not all-vs-all retrieval.
2. minimap2's frequency filtering is closer to the group-size problem, at a cost in sensitivity. Its statistic is not the same as group size (A10).
3. *[Reworded: Addendum 2, B1, B7.]* Chaining, MCAS and overhang tests are downstream discriminators. They cannot reduce the distinct pairs that exact retrieval must score.
4. Neither line of work answers what the P. falciparum groups are; they offer mechanisms for investigating it. No LexicHash modification is proposed from this pass.

## Addendum 2 (12 Dec 2026, after second review; version 3 of this log)

**B1. What MCAS solves, scoped (replaces the "What it is" line of A11 and point 3 of A12).**
- **The problem it solves.** Winnowmap2 addresses *allelic bias* in read-to-reference mapping [Jain 2022](https://doi.org/10.1038/s41592-022-01457-8) (Introduction; Results, overview). A read carrying a real variant can score better on a paralogous copy than on its true locus. MCAS assigns shorter substrings that are confidently alignable, so the variant-bearing part does not decide the whole read's placement. It relies on paralog-specific variants (PSVs) to tell copies apart.
- **Corrected wording.** MCAS is not a replacement for initial seed-based candidate generation. Within its own pipeline it narrows each substring's search with minimizer seeding, clustering and chaining (Methods). It uses existing mapping machinery to find confidently alignable read substrings and to resolve ambiguous placements downstream. It therefore does not directly address LexicHash's all-vs-all pair-generation cost.
- **What it is not.** It is not a general repeat-resolution method. That conclusion follows from its read-to-reference framework, not from any all-vs-all experiment.

**B2. Identical copies, qualified (replaces the corresponding A11 line).**
- **What the paper says** (Methods, MCAS): with 100%-identical duplicates, "a read sampled from either repeat copy will not contain an MCAS".
- **The general form.** A substring entirely contained in two indistinguishable repeat copies cannot get a unique placement from sequence evidence alone.
- **Reads that reach outside the copies.** A read that also covers unique flanking sequence or a PSV can still have MCASs from those parts; exploiting such evidence is the method's purpose.
- **For LexicHash** [derived]: one pair can carry both ambiguous repeat-derived evidence and discriminative evidence. Classing a whole pair as resolvable or not would lose that structure.

**B3. Colinearity is not overlap validation (extends A8).** A positional check answers two separate questions:
1. Do a pair's matching observations have a coherent positional relationship?
2. Does that relationship cover enough of both reads, with small enough overhangs, to support an overlap?

Chaining answers only the first. The second needs a separate test, such as miniasm's overhang rule (Li 2016 Algorithm 5). A positional method could be sound and still useless for LexicHash if selected suffixes rarely land inside the shared region (A10, question 2).

**B4. Implementation claims, pinned to versions** [code]. History was fetched (`git fetch --unshallow`) to check the tags; nothing was run. Winnowmap `src/options.c`:

| Winnowmap tag / commit | Date | Default occurrence handling |
|---|---|---|
| v1.0 (eb7ab75) | 2020-02-07 | `mid_occ_frac` = 0, "no masking" → no cap in map-pb, map-ont, ava-pb; asm presets only floor at 100; sr sets 1000 |
| v1.01 | 2020-05-28 | map-ont and asm presets set `mid_occ_frac` = 1e-5 (data-dependent cap); map-pb still none |
| commit e4e65c0 "tuning parameters" | 2020-07-05 | introduces the 5000 ceiling |
| v1.1, v1.11, v2.0, v2.03 (26a9ad1, 2021-05-08) | — | `mid_occ` = 5000 default |
| master 72403b3 (version string "2.03") | 2025-12-16 | same; the A5 code locations refer to this commit |

- **What the table shows.** The 5000 cutoff is an implementation fact of v1.1 and later. It is not in the 2020 paper's specification or the 2022 paper's text.
- **The tested version had it.** Winnowmap2's evaluated version (v2.03, Methods) has it.
- **A further discrepancy.** Winnowmap2 compares against "Winnowmap (v1.01)" (Methods). For ONT, v1.01 is not the unmasked v1.0 of the 2020 paper: its map-ont preset already caps at the top 1e-5 fraction.
- **minimap2.** The current-code details are pinned to v2.31-r1302 (commit 9bbf994, 29 Nov 2026), and the supplement details to 2.9-r746 (15 Mar 2018). Predecessor windows, skip rules and defaults are properties of those versions, not of minimap2 in general.

**B5. Objective, search procedure and reported result, kept apart for chaining throughout:**
- **Objective:** Eq. 1-2 (paper), or `comput_sc` (v2.31).
- **Search procedure:**
  - paper: h = 50 without improvement;
  - 2.9: `--max-chain-skip` 50 (25 in ava), skipping seeds already on chains;
  - v2.31: skip 25, iteration cap 5000, the extra best-in-range candidate, band, optional RMQ.
- **Reported result:** "almost always" optimal with h = 50 (paper, empirical, no bound). No later source I read reports how close current chains are to the optimum.
- **Consequence:** an approximate search does not inherit the exactness of the objective.

**B6. MCAS cost: exact formulation vs practical method (tightens A11).**
- O(|Q||R|) time and O(|R|) space is the cost of the *exact* MCAS computation (Methods; proof in Supplementary Note S1, not read). The paper calls this not scalable.
- The practical method's heuristics (sparse start positions, exponential growth, the length cap, minimap2's seeding, chaining and mapQ) come with no stated complexity bound.
- Its cost is reported only empirically: wall-clock time and memory "competitive" (Fig. 4, log scale, 24 threads).

**B7. Evidence boundary of Winnowmap2 (tightens A12).**
- **It shows:** confident local alignments reduce allelic bias in read mapping and downstream SV calling, including in repetitive regions of T2T chr8 and chrX.
- **It motivates:** using local evidence rather than one global read placement.
- **It does not show:** that local positional evidence separates true overlaps from repeat-sharing non-overlaps in an all-vs-all setting, or that it reduces read-pair enumeration.
- **Revised A12 point 3:** chaining and overhang tests are downstream discriminators. MCAS demonstrates downstream disambiguation by local sequence evidence in read-to-reference mapping. None of them reduces the distinct pairs that exact retrieval must score.

**Status.** The review's overall reading stands: neither weighted sampling nor MCAS is a direct solution to the large-group problem. The next evidence is the two A10 questions: what sequence structures produce the large P. falciparum groups, and where selected positions fall relative to known overlaps. No retrieval modification is proposed.

## Coverage

- Winnowmap 2020 came through a fetch tool's account of its full text. Its formulas were images, so the exact definitions were taken from the v1.0 code; check the §5 numbers, and which tool each belongs to, against the paper.
- The minimap2 supplement could not be fetched (the fetch service's rate limit), and Winnowmap2 was not read.
- *Addendum 1:* the supplement (sent by the user) and Winnowmap2 (author manuscript in PubMed Central) have since been read in full. Winnowmap2's supplementary material was not.
- *Addendum 2:* Winnowmap version history checked across tags (v1.0 to master); no code was run.
