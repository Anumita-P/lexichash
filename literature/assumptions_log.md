# Assumptions log: confirmed facts and open hypotheses

Started 15 Dec 2026 (no earlier file of this name was found in the repository). Confirmed facts and hypotheses are kept in
separate lists. A hypothesis moves to the confirmed list only with a check, named here. Dated entries; corrections are added,
never overwritten.

## Confirmed

| Date | Fact | How confirmed | Where |
|---|---|---|---|
| 15 Dec 2026 | Every pick keeps ≥ MIN_K + 1 = 15 real bases (default `--min_k 14`) | Code (Python line 163; C++ line 392) + 5 synthetic sets, minimum 15 | `evaluation/padding_audit/PADDING_AUDIT.md` 1.4, 3 |
| 15 Dec 2026 | Padding never creates a candidate key (*y* ≥ 14 is decided by real bases) | Derived (D1) + checked on 5 synthetic sets | PADDING_AUDIT.md D1, 3 |
| 15 Dec 2026 | Padding can raise a key's *y*, up to 32 | Derived (D2) + hand-built and synthetic cases | PADDING_AUDIT.md D2, 3 |
| 15 Dec 2026 | Padding base is `m ^ 3`: rank 3 for mask A/G, rank 1 for T/C; never rank 0 | Code (Python lines 10, 203; C++ line 156) | PADDING_AUDIT.md 1.2 |
| 15 Dec 2026 | Our offset *d* (both strands) does not depend on *y*, so padding cannot move it | Derived (algebra) | `coordinate_map_and_lsh_log.md` Addendum 1 |
| 15 Dec 2026 | Python original and reference C++ give identical values on padded picks | 1,655 cells compared, 695 padded, 0 disagreements | PADDING_AUDIT.md 3 |
| 15 Dec 2026 | All 41 NCTC sets are PacBio; their truth has no coordinates or strand; ≤ 1.5% opposite-strand pairs | Repository (`prepare_nctc.py`, `evaluation/README.md` batch 12) + Baharav et al. 2020 | `evaluation/PLAN_offset_validation.md` §2 |
| 15 Dec 2026 | MHAP (commit `f21c20a`) places overlaps by a two-pass upper median of 12-mer shifts, at most two records per shared hash, no repeat filter in stage 2 | Code | `mhap_median_and_dynamic_connectivity_log.md` A.1 |
| 15 Dec 2026 | A median lies in an interval holding more than half of the values | Derived (proof) | same file, A.2 |

## Hypotheses (not tested)

| Date | Hypothesis | What would test it | Status |
|---|---|---|---|
| 15 Dec 2026 | On the malaria reads, padding raises some keys' scores, including repeat-induced (false) keys | Count padded picks and raised keys on real data | Held (real data not approved) |
| 15 Dec 2026 | Padding inflation, multi-cluster offsets and chain drift occur across the NCTC benchmark, not only in malaria | `evaluation/PLAN_offset_validation.md`, all 41 sets per data set | Held (proposed, not approved) |
| 15 Dec 2026 | Repeat content in the NCTC genomes is low enough to ignore | Not to be assumed: measure it (plan 4.6) | Open |
| 15 Dec 2026 | The batch-46 "longest prefix" feature is partly inflated by padding | Same count, restricted to that feature | Held |
| 15 Dec 2026 | For most true keys, the true offset cluster holds a majority of matching masks | Per-key cluster shares on real data | Held (part of the deferred offset analysis) |
| 15 Dec 2026 | Repeats attract picks across many masks (no analogue of MHAP's per-hash cap) | Synthetic repeat genome, or real data | Open |
| 15 Dec 2026 | The end effect (selection drops candidates that run off the read end) costs a measurable share of true-pair masks | Synthetic overlap pairs near read ends | Open |
| 15 Dec 2026 | At 2,000 reads, recomputing components is cheaper than a dynamic connectivity structure | Derived from bounds, constants ignored | Open |
