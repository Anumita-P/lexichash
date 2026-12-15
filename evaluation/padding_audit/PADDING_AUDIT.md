# Padding audit: code and synthetic reads only

Written 15 Dec 2026. Answers review question (a): can the end-of-read padding produce false or artificially long candidate
matches, and under which masks? No real data, analysis batch, retrieval change or parameter change.

**Convention.** **Code** = read in the code at the lines cited. **Derived** = our argument, given in full. **Checked** =
confirmed on the synthetic cases of Section 3. **Ours** = interpretation or extrapolation, not tested.

Files: `padding_audit.py` (this folder; compiles `evaluation/pf_groups/sketch_positions.cpp` against the unchanged reference
C++ of branch `sketch-speed` and imports the unchanged original Python), `padding_audit_results.json` (all numbers below).

## 1. What the code does

1. **Where padding enters (Code).**
   - Python `LexicHash-main/LexicHash/LexicHash.py`, `hash_val` (lines 194–204): when the pick at index *p* has fewer than 32
     bases left, the value is completed with `mask[j] ^ 3` for the missing depths *j* (line 203).
   - C++ `mycode/lexic_hash.cpp` (branch `sketch-speed`): `pad_base` (line 156) and `hash_val` (lines 475–493). Every sketch path
     (reference, bitmap first phase, suffix-array descent) ends in this one `hash_val`, so all of them pad identically.
     Permutation mode pads with the last-ranked base; cyclic mode (the default, and the original) with `m ^ 3`.
2. **Which base is written (Code + Derived).** The encoding is A=0, T=1, G=2, C=3 (Python line 10; C++ lines 17–18), so
   `m ^ 3` maps A→C, T→G, G→T, C→A. This is **not** the complement (that would be XOR 1 in this encoding).
   Under the code's cyclic rank (*b* − *m*) mod 4:

   | mask base | padding base | rank of padding |
   |---|---|---|
   | A | C | 3 (last) |
   | T | G | 1 |
   | G | T | 3 (last) |
   | C | A | 1 |

   The padding is never rank 0, so it never equals the mask's preferred base.
3. **Selection treats the end differently from the value (Code).** `extend_candidates` drops a candidate that runs off the end
   (Python line 182, C++ line 451), i.e. ranks "end of read" below every base. The value written for a padded pick then uses
   rank 1 or 3. This mismatch matters only if values were compared by order. They are not: the prefix tree splits rows on
   equality of 2-bit characters (`get_matching_sets`, Python lines 280–316, C++ from line 1111) and
   `bottom_up_pair_aggregation` gives each key the largest shared length *k* (Python lines 318–344, C++ line 1167).
   **So the code comment "lexicographically last rank" being wrong for T/C has no effect except through equality.**
4. **Every pick keeps at least 15 real bases (Code).** Starts run over `np.arange(len(seq) - MIN_K)` (Python line 163;
   C++ `lim = size - MIN_K`, lines 392, 565, 643), so *p* ≤ *L* − MIN_K − 1 and the real part *t* = *L* − *p* ≥ MIN_K + 1 = 15
   at the default `--min_k 14` (`run_module.py` line 33).

## 2. Consequences (Derived)

- **D1. Padding never creates a candidate.** A key needs *k* ≥ MIN_K equal leading characters (Python line 313, C++ line 1147).
  Padding starts at depth *t* ≥ MIN_K + 1, so the first MIN_K characters of both values are real bases and their equality is
  real sequence equality. ∎ This holds for every mask and both modes.
- **D2. Padding can make a match artificially long, up to 32.** Let the two picks have *t*_A ≤ *t*_B real bases and agree on
  all *t*_A of A's.
  - Depths in [*t*_A, *t*_B) compare A's padding with B's real bases; depths ≥ *t*_B compare padding with padding, and that is
    identical because it depends only on the mask and the depth.
  - (a) **Both padded with the same real tail** (*t*_A = *t*_B): *y* = 32 whatever the true shared length (≥ 15).
  - (b) **One padded**: *y* = *t*_A + *e*, where *e* is the run of B's real bases that happen to equal the padding (and *y* = 32
    if that run reaches *t*_B).
  - The real shared length is min(*y*, *t*_A, *t*_B). The code reports *y*.
- **D3. Under which masks.** All of them. Case (a) needs only equal real tails. In case (b) a genuine continuation equals the
  padding with probability about 1/4 per depth for uniform random sequence, whatever its rank. A bias by mask class could
  arise only where B's pick won a tie at that depth (its base then leans to rank 0, which no padding has). Permutation mode
  changes the rank but not the equality, so it inflates the same way.
- **D4. What it affects.**
  - **Pair scores and ranking (Code + Derived).** LexicHash scores a key by its largest *k* and outputs the top α·*n* keys, so
    an inflated *y* can raise a key past the cut. A pair whose reads share only a 20-base segment at both their ends (for
    example two copies of a repeat, from different loci) scores 32 (Section 3, hand-built case).
  - **Our offsets are immune (Derived).** For a reverse-complement row *s* = *L* − *p* − *y*, so on '−' keys
    *d* = *s*_lo + *s*_hi + *y* = *s*_fwd + *L*_rc − *p*_rc, and on '+' keys with both rows reverse-complement
    *d* = (*L*_lo − *p*_lo) − (*L*_hi − *p*_hi). *y* cancels in every case, so padding cannot move an offset or the
    coherence built on it. **This narrows `literature/coordinate_map_and_lsh_log.md` Part 1.3 (iv)** (see its Addendum 1):
    padded masks need excluding or truncating only where a block's extent [*s*, *s* + *y* − 1] is used, not for *d*.
  - **Our counts.** The matching-mask count (*y* ≥ 14) is decided by real bases (D1), so N14 and coherence are unaffected.
    The longest shared prefix (MAXY, and the batch-46 "longest prefix" classifier feature) can be inflated. How much on the
    malaria reads is unknown: counting it needs real data, so it is held.
- **D5. A separate end effect (Code; not padding).** Because selection drops a candidate that runs off the end (item 3), a
  locus near one read's end can lose to another locus of that read while winning in a read that continues past it. The two
  reads then pick different loci and the mask misses the pair. Not quantified here.

## 3. Synthetic checks (Checked)

**Hand-built (original Python).** Mask `CGGCGCCAATTCCATCACATCTTTGTCTTGGG`; read A ends with the mask's first 20 bases, preceded by
filler that never contains the mask's first base, so A's pick has *t* = 20 real bases and 12 padded.

| pair | true shared bases | reported *y* |
|---|---|---|
| A vs A2 (another read with the same last 20 bases, different filler) | 20 | **32** |
| A vs Bx (continues with exactly the padding bases) | 20 + chance | **32** |
| A vs Bn (continues with other bases) | 20 | 20 |

**Random synthetic sets (reference C++, 64 cyclic masks, both strands, 300 reads each, random strand per read).**
"Cells" are (row pair, mask) with *y* ≥ 14. Truth is genome-interval overlap with the right strand relation.

| set | reads | picks padded | cells | inflated cells | to 32 | keys | keys raised | raised keys true | raised into top 4*n* only by padding |
|---|---|---|---|---|---|---|---|---|---|
| random_long (2–8 kb, error-free) | 300 | 0.47% | 96,141 | 158 | 17 | 2,251 | 2 | 2 | 1 |
| random_short (60–400 b) | 300 | 10.3% | 38,710 | 1,457 | 157 | 929 | 19 | 19 | 0 |
| shared_ends (20 shared read ends) | 300 | 1.1% | 315,005 | 1,613 | 916 | 6,400 | 13 | 13 | 0 |
| random_long, 10% substitutions | 300 | 0.43% | 4,308 | 6 | 0 | 1,730 | 5 | 5 | 0 |
| shared_ends, 10% substitutions | 300 | 1.3% | 10,437 | 26 | 24 | 3,888 | 20 | 20 | **6** |

- In all five sets: the smallest real part of any pick was 15 bases; **no cell had *y* ≥ 14 decided by padding and no key
  existed only because of padding** (D1).
- The original Python and the reference C++ gave the same value in all 1,655 cells compared, 695 of them padded picks.
- With 10% substitutions and shared ends, raised keys gained 3–17 bases (several from 15 to 32), and 6 keys entered the top
  4*n* only because of padding. In error-free sets, scores saturate at 32 through other masks, so raises were 1–4 bases.
- Extension past a padded pick whose real bases all matched, per distinct pick, by mask base at the first padded depth
  (random_short, *n* ≈ 540–570 each): A 0.24, T 0.26, G 0.26, C 0.27. No difference by mask class, consistent with 1/4 (D3).
  The other sets have too few distinct picks to compare.
- **Limit.** The genomes are random, with no repeats, so every raised key was a true overlap. On a repetitive genome, a key
  that shares ≥ 15 real bases through a repeat copy at both read ends can be raised in the same way (hand-built case A vs A2).
  How often that happens on real reads is **Ours** and untested.

## 4. Options noted for review, not applied

1. Report the real shared length min(*y*, *t*_A, *t*_B). This needs *t* per pick, which the original never stores.
2. Allow only starts with 32 real bases (*p* ≤ *L* − 32). This changes the sketch and the byte-identity reference.
3. Keep the sketch, and drop or truncate padded masks only in our own analyses that use block extents or MAXY.
