# Plan: depth-14 collision volume avoided by rare-first prefix filtering (measurement only)

**Status:** precommitted 17 Dec 2026, before any number, as recommended in the review of 17 Dec. Changes go in dated addenda.

This is a measurement only:
- no join is implemented and no LexicHash is rerun;
- no claim is made that saved volume is saved runtime.

## 1. Formulation (`literature/topk_join_reading_log.md` §0 and Addendum 1)
- **Slots and tokens.** Each read *u* has 2 × 500 slots: (mask *m*, strand row *r* ∈ {*u*⁺, *u*⁻}). A slot's token is
  (*m*, strand label, *b*ₘ(*r*)), where *b*ₘ(*r*) is the row's depth-14 prefix under mask *m*.
- **Records.** These give the strand-doubled record of 1,000 tokens. The opposite-orientation join uses the strand-swapped
  record, which holds the same buckets.
- **Global token order: rare first.** Tokens are ordered by bucket size, the number of sketch rows sharing *b*ₘ under mask *m*,
  then by mask, then by strand label. No record holds two tokens with the same (mask, label), so the order is global and
  consistent.
- **Threshold.** τ = *s_B*, the B-th key's strand-OR score (`count_ge` at t = 14) in that run, from `count_retrieval_*.csv`.
  - The doubled overlap is at least *S*, so every key with *S* ≥ *s_B* has doubled overlap ≥ τ.
  - Each record's prefix is therefore its 1,000 − τ + 1 rarest slots (Xiao's Lemma 1 for an overlap threshold).
- **Collisions.** A collision is a pair of rows from different reads sharing a bucket under a mask. Same-read pairs are
  excluded; a collision's key orientation comes from the two rows' strands.
  - A collision is **enumerated** under prefix filtering only if **both** slots lie in their records' prefixes.
  - It is **avoided** otherwise.
- **Static threshold.** τ is fixed at the final *s_B*. Xiao's dynamic threshold starts lower and rises, so this is an
  **upper bound** on what prefix filtering alone saves.
- **Scope of filters.** Positional and suffix filtering are not modelled.

## 2. Quantities per run (all Stage 2 runs, four cohorts)
- **Volume:**
  - V′(14): all collisions;
  - the enumerated volume E, and the avoided share 1 − E / V′(14);
  - E / V′(cutoff), where V′(cutoff) is MAXY's volume at the run's 5n cutoff level, counted the same way;
  - τ and the prefix length.
- **Candidates:** distinct keys with at least one enumerated collision, as a share of the depth-14 universe.
- **Correctness check:** every universe key with *S* ≥ *s_B* must be a candidate. The number missing must be 0.

## 3. Reporting
- Per-run values, and per-set distributions (each set the mean of its seeds) for each cohort, with NCTC and *P. falciparum* in
  front.
- No pass/fail rule. The question is only whether rare-first exact filtering has a realistic opportunity, read beside the
  10–100× gap measured in `COUNT_RETRIEVAL.md`.

## 4. Outputs
- `evaluation/offset_validation/prefix_volume.py`;
- `evaluation/results/offset_validation/prefix_volume_{cohort}.csv`;
- `PREFIX_VOLUME.md`.
