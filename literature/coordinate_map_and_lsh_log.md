# Reverse-complement coordinate map; banding, MHAP and undoable union–find

Written 15 Dec 2026. This covers item 1 (derivation from code) and item 2 (reading) of the pass approved that day. Not done here, by decision: the coordinate-error or three-read-chain analysis on real data, any analysis batch, retrieval change or parameter change.

**Convention.**
- **Code** means established by reading the code at the lines cited.
- **Derived** means our mathematics.
- **Checked** means confirmed by the synthetic unit check in Part 1.4.
- **Established** means stated in a paper read here.
- **Ours** marks our extrapolation.
- "(not read in full)" marks a paper cited without a full read.

---

## Part 1: the reverse-complement coordinate map

### 1.1 What the code establishes

The original Python is `LexicHash-main/LexicHash/LexicHash.py`. The reference C++ is `mycode/lexic_hash.cpp` on the `sketch-speed` branch. Our position tool is `evaluation/pf_groups/sketch_positions.cpp`, and our offset code is `evaluation/pf_groups/pf_groups_analysis.py`.

1. **Reverse-complement rows are sketches of a separate string.**
   - Python `sketching` (lines 135–138) runs the same `lexicographic_first` on `seq_utils.revcomp(seq)`. Rows *n*…2*n*−1 are appended after the forward rows (lines 101–108).
   - The C++ does the same (`get_seq_sketch`, lines 895, 906–909, 919–923; `reverse_complement`, line 265, reverses the string and complements A↔T, G↔C).
   - So a pick in a reverse-complement row is a start index *p* **in the coordinates of rc(read)**, counted from rc's own first base.
2. **The original program never stores or uses positions.**
   - `lexicographic_first` returns only `hash_val(lex_first_idx)` (lines 194–207).
   - Pair output is (read 1, read 2, match length, strand label), and the label is '−' when exactly one of the two rows is a reverse-complement row (line 341).
   - **Every coordinate map below is therefore our construction**, not the authors'. Our `sketch_positions.cpp` recovers the start with the reference C++ routines and checks it against the reference first phase (`--check_ref`). Earlier, 2,000,000 of 2,000,000 (row, mask) values matched the stored sketches.
3. **Valid starts and ties.**
   - Starts run over `np.arange(len(seq) - MIN_K)`, that is 0 ≤ *p* ≤ *L* − 15 with MIN_K = 14 (line 163; default `--min_k 14` in `run_module.py`).
   - A start whose substring runs off the end at depth *j* is dropped there (`if loc+j < len(seq)`, line 182).
   - Ties keep the first candidate in increasing start order (line 192). So a forward row keeps the **leftmost** tied copy, and a reverse-complement row keeps the leftmost copy in rc coordinates, which is the **rightmost** copy in forward coordinates (derived from 1).
4. **Padding.**
   - When a pick has fewer than 32 bases left, the value is padded with base `mask[j] ^ 3` at depth *j* (Python lines 200–203; C++ `pad_base`, line 156).
   - Under the code's ranking, rank = (*b* − *m*) mod 4, the padding base ranks last only when *m* ∈ {0, 2}. When *m* ∈ {1, 3} it ranks second (derived: ((*m* ⊕ 3) − *m*) mod 4 is 3, 1, 3, 1 for *m* = 0…3). The code comment says "lexicographically last rank", which holds under the paper's XOR ranking, not the code's modular one.
   - Padded positions are not sequence. A match length *y* computed from two values (shared leading bases of their XOR) can extend into padding.
5. **Our offset code** (`pair_masks`, `key_positional`, lines 186–206 and 353–380):
   - Per mask, the row pairing is chosen as the larger *y* of the two pairings for the key's strand: (*a*, *b*) and (*a*′, *b*′) for '+'; (*a*, *b*′) and (*a*′, *b*) for '−'. Ties go to the first pairing.
   - A pick at *p* in a reverse-complement row of a read of length *L* gives forward block start *s* = *L* − *p* − *y*.
   - The offset is *d* = *s*_lo − *s*_hi on '+' keys and *d* = *s*_lo + *s*_hi + *y* on '−' keys.

### 1.2 The forward block of a reverse-complement pick (derived)

- rc(*r*)[*q*] = comp(*r*[*L* − 1 − *q*]). A matched block of *y* bases starting at rc position *p* covers rc positions *p*, …, *p* + *y* − 1, which are forward positions *L* − 1 − *p* down to *L* − *p* − *y*.
- So the forward block is [*L* − *p* − *y*, *L* − *p* − 1], and its **lowest forward coordinate is *s* = *L* − *p* − *y*** (what the code uses).
- **The off-by-one case.** The pick's own first base (rc position *p*) is forward position *L* − 1 − *p* = *s* + *y* − 1: the **last** base of the forward block, not the first. The *t*-th base of the matched string as read along the pick is forward position *L* − 1 − (*p* + *t*).
- This is the error fixed earlier in the reference-mapping projection. The centre of a 14-base pick was first projected with the forward rule (*s* + 7) and then correctly as *L* − *p* − 8, which is the 7th base of the string as read along the reverse-complement pick.

### 1.3 Read-to-read relations (derived)

Consider a genuine matched block between reads lo and hi.

- **'+' keys.** Forward position *s*_lo + *t* of lo is the same genome base as forward position *s*_hi + *t* of hi, for 0 ≤ *t* < *y*. So *x*_hi = *x*_lo − *d*, with *d* = *s*_lo − *s*_hi. This is exact for every base in the block.
- **'−' keys.** Position *s*_lo + *t* of lo matches position *s*_hi + *y* − 1 − *t* of hi.
  - The exact invariant is *x*_lo + *x*_hi = *s*_lo + *s*_hi + *y* − 1.
  - **The code's *d* = *s*_lo + *s*_hi + *y* is this invariant plus 1.** The constant cancels in offset coherence, which compares each mask's *d* with the key's median, so coherence is unaffected. As an exact coordinate map it is off by one, and it must be corrected before *d* is used as a label.
- **Midpoint coordinates.** Use *u* = *x* − (*L* − 1)/2, or the integer form *v* = 2*x* − (*L* − 1). Reverse complementing a read maps *u* → −*u* exactly, because forward *x* ↔ rc position *L* − 1 − *x*.
  - '+': *u*_hi = *u*_lo + *b*, with *b* = (*L*_lo − *L*_hi)/2 − *d*.
  - '−': *u*_hi = −*u*_lo + *b*, with *b* = *D* − (*L*_lo + *L*_hi)/2 + 1, where *D* = *s*_lo + *s*_hi + *y* − 1.
  - In the label group (*a*, *b*), *a* ∈ {+1, −1}, composition is (*a*₁, *b*₁) then (*a*₂, *b*₂) = (*a*₁*a*₂, *a*₂*b*₁ + *b*₂) when maps are applied left to right. The inverse is (*a*, −*a*·*b*). The two-variable affine labels of Lesbre et al. (2025) contain this group.
- **Where "exact" ends.**
  - (i) Per matched base pair: exact, provided the block is genuine (the same genome copy in both reads) and contains no padding.
  - (ii) Per read pair: not exact. Insertions and deletions make the true base-to-base map a monotone staircase, so one affine label per pair is a summary.
  - (iii) Repeats: tie-breaking (1.1, item 3) can make the forward row and the reverse-complement row of one read pick **different copies** of an exact repeat of 32 bases or more. Masks of one key can then give different offsets with no sequencing error at all. This is a code-established source of multi-cluster offsets.
  - (iv) *[Narrowed: Addendum 1, 15 Dec 2026 — offsets do not depend on y.]* Padding: a block running into padding (*p* + *y* > *L*_row) has no forward coordinate for its padded part. The code's *s* = *L* − *p* − *y* is then not a sequence position, and on a forward row the block runs past the read end. Such masks must be excluded or truncated to *p* + *y* ≤ *L*_row before any map is used.

### 1.4 Synthetic unit check (algebra only; no real data)

- **Setup.** One random 3,000-base genome with no errors. lo = G[200:1700]. hi = G[1000:2600] for '+', and hi = rc(G[1000:2600]) for '−'. 300 masks from the original `get_masks`.
- Picks came from the **original Python `lexicographic_first`**. Its start was recovered as the leftmost valid start whose value, computed with the code's own padding, equals the returned value.
- **Results.**
  - '+': 160 matching masks (*y* ≥ 14; 1 block with padding skipped). The derived base-for-base map held on 160 of 160, and the code's *d* equalled the exact offset on all.
  - '−': 160 matching masks (1 padded block skipped). The map held on 160 of 160, and the code's *d* minus the exact invariant was **+1 on every mask**.
- This checks the algebra and the off-by-one. It says nothing about error rates, repeats or real reads: those are the deferred analysis.

### 1.5 Still to settle before any real-data check (for review)

1. Whether to report offsets in the code's convention, with *d* corrected by −1 on '−' keys, or in midpoint coordinates.
2. *[Narrowed: Addendum 1 — needed only where block extents or MAXY are used.]* Whether padded blocks are dropped or truncated, and how often they occur. Counting them would need real data, so it is held.
3. How to treat masks whose two pairings tie (*y*₁ = *y*₂), which currently go to the first pairing.

---

## Part 2: reading

**How the papers were read.** Each one came through a fetch tool's account of its full text, not the text itself, so check exact numbers against the papers before reuse.

| Paper | Copy read |
|---|---|
| MMDS chapter 3 | Authors' copy at Stanford; first 100k of 138k characters, through Section 3.8.4 |
| Broder 1997 | Copy in a Princeton course archive |
| Har-Peled, Indyk & Motwani 2012 | Open journal version of Indyk & Motwani 1998 |
| MHAP | bioRxiv preprint v1. Its equations were lost in extraction; the published version (Nature Biotechnology, with an erratum) was not accessible. |
| Galil & Italiano 1991 | Columbia technical report version, via CORE |
| Westbrook & Tarjan 1989 | Not read in full. The Princeton report is a scan with no text, and the publisher is paywalled. Only its definition of de-union is quoted below, from the published text as shown in a search result. |

### 2.1 Broder 1997: resemblance and containment

[Broder 1997](https://doi.org/10.1109/SEQUEN.1997.666900)

1. **Formulation.**
   - Resemblance r_w(A, B) = |S(A) ∩ S(B)| / |S(A) ∪ S(B)|, over the sets (or multisets) of *w*-shingles. Containment c_w(A, B) = |S(A) ∩ S(B)| / |S(A)|.
   - Theorem 1 (Section 3): under a uniformly random permutation, the smallest element of the union lies in both sets with probability r_w(A, B). Estimators from the *s* smallest elements (MIN_s) are unbiased for resemblance; MOD_m samples also give containment.
2. **Assumptions.** The permutation is uniformly random; practical families are deferred to the min-wise independence work.
3. **Complexity.** Sketches are linear-time; comparing two sketches is linear in sketch size.
4. **Noise.** Not modelled. Resemblance ignores order, and the paper notes it is not transitive.
5. **Transfers.**
   - The collision theorem underlies our Theorem 3 (MinHash collision probability equals Jaccard).
   - Containment is the measure for a small read inside a large one; the paper notes its estimate is error-prone for very short documents.
6. **Needs adaptation.** The paper does not combine several minima into one key. Banding comes from the LSH literature below.

### 2.2 Indyk & Motwani 1998, journal version Har-Peled, Indyk & Motwani 2012

[Indyk & Motwani 1998](https://doi.org/10.1145/276698.276876) (read in its journal version, [Har-Peled et al. 2012](https://doi.org/10.4086/toc.2012.v008a014))

1. **Formulation.**
   - Definition 3.3: a family is (r₁, r₂, p₁, p₂)-sensitive if near pairs (distance ≤ r₁) collide with probability ≥ p₁ and far pairs (> r₂) with probability ≤ p₂.
   - Amplification: each table hashes by a concatenation *g* = (*h*₁, …, *h*_k), and *L* independent tables are kept.
2. **Assumptions.**
   - The tables use independent random functions.
   - The guarantee is for a fixed radius (the decision version) and is *c*-approximate: pairs between r₁ and r₂ are unconstrained.
3. **Complexity.**
   - Theorem 3.4: *k* = ⌈log_{1/p₂} n⌉ and *L* = n^ρ / p₁, with ρ = log(1/p₁) / log(1/p₂).
   - Query time is O(n^ρ / p₁) and space O(n^{1+ρ} / p₁). The failure probability is ≤ 1/3 + 1/e.
   - Bit sampling for Hamming distance gives ρ = 1/*c* (Proposition 3.8, Corollary 3.10).
4. **Noise.** Not modelled beyond the near/far gap.
5. **Transfers.** The AND (concatenate) then OR (many tables) structure behind banding.
6. **Needs adaptation.**
   - The theorem promises one near neighbour with constant probability. It does not promise **every** near pair, which is what candidate retrieval needs; that is a per-pair recall question (2.3).
   - When p₁ is close to p₂, ρ → 1 and there is little saving over a scan (Remark 3.5).
   - **Ours.** At 15% error a true pair's per-mask match rate (≈ 0.06–0.09 measured earlier for *y* ≥ 14) is small in absolute terms. Choosing *k* = log_{1/p₂} n would drive p₁^k toward zero.

### 2.3 Leskovec, Rajaraman & Ullman, *Mining of Massive Datasets*, chapter 3

[Leskovec et al. 2020](https://doi.org/10.1017/9781108684163), chapter copy from the authors' site.

1. **Formulation.**
   - Section 3.4.1: the signature matrix is cut into *b* bands of *r* rows, each band hashed to its own bucket array. A pair is a candidate if it shares a bucket in any band.
   - Section 3.4.2: P(candidate) = 1 − (1 − *s*^r)^b, with threshold ≈ (1/*b*)^{1/r}. Example 3.11 is your slide: *b* = 20, *r* = 5, *s* = 0.8 gives about 0.00035 false negatives.
   - Section 3.6.3: AND gives p^r and OR gives 1 − (1 − p)^b; banding is an AND then an OR, and constructions can be cascaded.
2. **Assumptions.**
   - Functions are "statistically independent" (Section 3.6.3).
   - Two vectors share a bucket only if identical (Section 3.4.1).
   - Hash functions simulate random permutations when *k* is large and collisions are rare (Section 3.3.5).
3. **Complexity.** One pass over the signatures per band; not stated as a theorem.
4. **Noise.** Not modelled. Section 3.4.3 suggests verifying candidates by signature agreement, then by the actual items.
5. **Transfers.** The per-pair formula 1 − (1 − p^r)^b is the right tool for recall, unlike the nearest-neighbour bound in 2.2.
6. **Needs adaptation, and a correction to what I said earlier in chat.**
   - Independence holds **within a fixed pair**: with independently drawn masks, the collision events of one pair are independent, so its band probability is p^r with that pair's own p.
   - What fails is the use of one p for all pairs. True pairs differ (overlap length, local error), so recall over pairs is the **average** of 1 − (1 − p_i^r)^b over pairs, which is not the formula at the average p.
   - Earlier I said masks are "not independent because a long overlap raises all of them". That mixed up dependence across pairs with dependence within a pair; it is narrowed in this log.
   - Lexicographic masks are also not uniformly random permutations, so p_i is not J_i exactly (our Theorem 3 caveat). Independence across independently drawn masks still holds for a fixed pair.

### 2.4 MHAP: Berlin et al. 2015

[Berlin et al. 2015](https://doi.org/10.1038/nbt.3238); read as the bioRxiv preprint [Berlin et al. 2014](https://doi.org/10.1101/008003) v1, whose equations did not survive extraction.

1. **Formulation.**
   - Stage 1: *H* hash functions on 16-mers (MurmurHash3 seeding an XORShift generator), keeping one minimum per function. *H* is 512 by default, 1,256 for "sensitive".
   - Indexing: the *h*-th min-mer of each read goes into the *h*-th of *H* shared tables. Hits are counted per read, and a pair passes if it shares at least *x* min-mers. **No banding**: this is an OR over single hashes with a count threshold.
   - Stage 2: all 12-mers with positions; the overlap is placed by the **median difference in position of matching 12-mers**, extended 30% each side for indels, and the matches are recounted inside it. About 40% of stage-1 pairs pass.
2. **Assumptions.**
   - Random, independent errors.
   - Negligible hash collisions and repeated *k*-mers.
   - Inbred or haploid genomes; parameters tuned to the P4C2/P5C3 chemistries.
3. **Complexity.** Per-read work proportional to *H* rather than to read length; naive all-pairs is O(N²L²).
4. **Repeats and noise.**
   - The preprint **excludes** *k*-mers above 0.001% of all *k*-mers before hashing. It describes no tf-idf weighting.
   - The tf-idf weighting described in the Canu paper (2017) is a **later** MHAP version.
   - Shared min-mers follow a binomial with p = J (Methods; the equation was not readable).
5. **Transfers.**
   - **Established.** Stage 2 uses agreement of position differences: a median-offset check, a published precedent close to our positional coherence.
   - **Established.** MHAP retrieves by counting single-hash hits, not by banding. That is the "counting collisions" alternative I contrasted with fixed bands.
6. **Needs adaptation, and what we should not assume.**
   - Neither the frequency cutoff nor the later tf-idf weighting has been shown here to help on malaria reads. MHAP's sensitivity figures (e.g. about 150 16-mers giving > 80% sensitivity at 15% error for mapping 10 kb reads) are for its own data and *k*.
   - **Ours.** The relevant difference from LexicHash is that MHAP's stage 2 looks at *all* 12-mers with positions, whereas our offsets come from at most 500 picks.

### 2.5 Undoing merges: Westbrook & Tarjan 1989, and the Galil & Italiano survey

[Westbrook & Tarjan 1989](https://doi.org/10.1137/0218001) (not read in full; the definition below is from its published text) · [Galil & Italiano 1991](https://doi.org/10.1145/116873.116878)

1. **Formulation.**
   - Westbrook & Tarjan define de-union as: undo the most recently performed union operation that has not yet been undone. **This is LIFO rollback.**
   - The survey (Section 4) uses the same definition (Mannila and Ukkonen's deunion), with "live" and "dead" unions.
   - Section 7, unlimited backtracking: backtrack(i) undoes the last *i* live unions; still LIFO.
   - Section 5, **arbitrary deunion(i)**: undo the *i*-th union performed, **not necessarily the latest**. This is a separate, harder problem.
2. **Assumptions.**
   - Separable or nonseparable pointer machines (survey, Section 1).
   - Motivated by Prolog unification with backtracking, where undo order follows the search stack.
3. **Complexity.**
   - LIFO deunion: Θ(log n / log log n) amortized with union by size or rank and path splitting or halving, O(n) space. The lower bound is for separable pointer algorithms (survey Section 4.1, Theorem 4.1.1).
   - Path compression with deunions gives only O(log n) amortized under any union rule (survey Section 4.1, example).
   - Arbitrary deunion: O(log n) worst-case (Mannila–Ukkonen, via topology trees and stamping). The lower bounds are Ω(log n) separable and Ω(log log n) nonseparable (survey Section 5, Theorem 5.1). The survey reports that Mannila and Ukkonen's original linking method is incorrect.
   - The survey (Section 9) lists all of these as open for better bounds.
4. **Contradictions.** None of this decides **which** union to undo. The operations only undo what they are told to.
5. **Transfers.**
   - **Established.** Rollback union–find is LIFO, so undoing an early merge undoes every later merge first. This confirms the expectation stated before reading.
   - **Established.** Undoing an arbitrary earlier union out of order exists as a distinct problem (arbitrary deunion) at O(log n) worst case.
6. **Needs adaptation (ours).**
   - Arbitrary deunion undoes one recorded union. It does not handle a component held together by several redundant pieces of evidence: an edge that only confirmed a cycle is not a union, so removing a union whose two sides are also linked by other kept edges would wrongly split them.
   - Handling that is fully dynamic connectivity (deleting any edge of a graph), the problem of [Holm, de Lichtenberg & Thorup 2001](https://doi.org/10.1145/502090.502095) (not read in full). It was deferred earlier because we assumed insertion-only processing.
   - **This reverses part of that deferral.** If audit-and-split is ever wanted with redundant evidence kept, the general problem is edge deletion in a graph, not undoing a union.
   - Your distinction still stands: every structure here says how to undo, none says what should be undone.

---

## Summary for review (no proposals)

1. **The coordinate map.**
   - Exact per matched base for genuine, unpadded blocks: code-established inputs, derived algebra, checked on synthetic reads.
   - The '−' offset in our code is the exact invariant plus 1. That is harmless for coherence, but must be corrected before *d* is used as a relation.
   - Midpoint coordinates make a strand flip exactly *u* → −*u*.
   - Not exact per read pair: indels give a staircase.
   - Two code-established hazards: tie-breaking picks different repeat copies on the two strands, and padding can enter *y*.
2. **Banding.**
   - The right recall formula is per pair, averaged over pairs. Independence holds within a pair with independently drawn masks.
   - The nearest-neighbour guarantee does not promise all near pairs.
   - MHAP itself does not band. It counts single-hash hits, then checks agreement of position differences.
3. **Undoing merges.**
   - Rollback union–find is LIFO. Out-of-order undo exists as arbitrary deunion, at O(log n).
   - Redundant evidence turns the problem into dynamic connectivity.
   - Deciding what to undo is untouched by all of it.

The real-data check of offset uncertainty and three-read chains remains held for your review and approval.

## Review, 15 Dec 2026: current findings and next questions

**Current findings agreed in review.** These record decisions and constraints, not new results.

1. **Coherence is not yet a read-to-read coordinate relation.**
   - The '−' offset must be corrected by −1 (Part 1.3) before offsets are composed across edges.
   - The midpoint form (*u* → −*u* under a strand flip) is the representation to use.
2. **Offset spread is not sequencing uncertainty alone.**
   - Exact repeats of 32 bases or more can give several offset clusters in error-free reads (Part 1.3 (iii), code-established).
   - Any edge representation must separate ambiguity (several placements) from displacement (drift from sequencing errors).
3. **Padding is a separate correctness concern.**
   - Padding can extend *y*, and its rank depends on the mask base (Part 1.1 item 4).
   - It needs a code-level audit before match lengths are used as confidence weights.
4. **Rollback union–find is not a general answer to inconsistent evidence.**
   - LIFO undo fits only a stack-shaped merge history.
   - Keeping redundant evidence and later deleting arbitrary edges is a different problem, so Holm et al. is relevant again (Part 2.5).
5. **MHAP is a precedent for keeping two steps apart:** hash-hit evidence (stage 1) and positional overlap estimation (stage 2, median position difference). The position estimate is not part of the hash match itself (Part 2.4).
6. **Banding recall is per pair.** Independence within a pair does not justify one global recall estimate when pairs differ in match rate. The relevant quantity is pair-level recall averaged over pairs (Part 2.3).

**Next literature/code pass: three questions.**
- *[Answered: `evaluation/padding_audit/PADDING_AUDIT.md`.]* (a) Can padding produce false or artificially long candidate matches, and under exactly which masks? This is a code audit, with synthetic cases only.
- *[Answered: `mhap_median_and_dynamic_connectivity_log.md`, Part A.]* (b) How does MHAP's median-position estimator behave under repeated sequence and several positional clusters? This is reading: MHAP methods and code documentation.
- *[Answered: same file, Part B.]* (c) Which dynamic graph structures support arbitrary edge deletion while keeping useful connectivity or consistency information, and what would their costs mean at LexicHash's scale? This is reading: Holm et al. 2001 and the structures it builds on.

**Still held.**
- The real-data offset-uncertainty and three-read-chain analysis. It is to be proposed separately for review before it runs.
- No retrieval algorithm is to be built from these findings yet: they are constraints a valid algorithm must handle.

## Addendum 1 (15 Dec 2026): padded blocks and the offset *d*

Affects Part 1.3 (iv) and Part 1.5 item 2 (pointers added there). Source: `evaluation/padding_audit/PADDING_AUDIT.md`, D4.

- **Correction (Derived).** The offset *d* does not depend on *y*. With *s* = *L* − *p* − *y* for a reverse-complement row:
  on '−' keys *d* = *s*_lo + *s*_hi + *y* = *s*_fwd + *L*_rc − *p*_rc; on '+' keys with both rows reverse-complement
  *d* = (*L*_lo − *p*_lo) − (*L*_hi − *p*_hi); on '+' keys with both rows forward *y* never enters. So a padded block cannot move
  *d* or the coherence built on it. Part 1.3 (iv) said such masks "must be excluded or truncated before any map is used"; that
  holds only for uses of a block's extent [*s*, *s* + *y* − 1] or of MAXY, not for *d*.
- **Unchanged.** The '−' off-by-one of Part 1.3 (*d* = exact invariant + 1) and the anchor (the pick's first base is the last
  base of the forward block) both stand: the anchor *L* − *p* − 1 does not involve *y* either.


## Review, 15 Dec 2026 (second): validation cohorts

Decisions recorded (no experiment authorised): NCTC (all 41 sets, reported per data set) is the primary validation and
*P. falciparum* a complementary stress test; within-pair ambiguity and across-chain drift are measured separately; a mapper's
primary alignment is not truth in repeats. The proposed analysis, with definitions fixed in advance and the approvals it needs,
is `evaluation/PLAN_offset_validation.md`. Facts found while writing it: NCTC is single-technology (PacBio), its truth has no
coordinates or strand, and it has ≤ 1.5% opposite-strand pairs, so '−' relations can be tested only on malaria (and the
*E. coli* HiFi/Nanopore sets, if included).
