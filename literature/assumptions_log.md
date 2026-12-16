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
| 15 Dec 2026 | **Correction to the 15 Dec "≤ 1.5% opposite-strand" row:** that share describes the NCTC truth file, not the reads. The SJS pipeline keeps only same-orientation DALIGNER alignments; on the references 21–41% (median 32%) of overlapping, uniquely placed read pairs are on opposite strands | Code (`Bacterial_pipeline_part2.py` lines 125, 148, commit `b8305f3`) + minimap2 placements, 38 sets | `evaluation/PLAN_offset_validation.md` Addendum 3; `evaluation/results/offset_validation/README.md` |
| 15 Dec 2026 | Padding puts false keys into the pool on real NCTC reads, strongly depending on the mask set (keys entering only through padding: median 0 / 4 / 32 per set for seeds 1 / 2 / 3; max 184) | Step 1, 41 sets × 3 seeds; error-free simulations median 0 | results README, "Padding" |
| 15 Dec 2026 | Several offset clusters per key occur without sequencing errors (error-free reads: median 5.4% of pool keys) | Step 4 simulations, 38 sets | results README, "Within-pair ambiguity" |
| 15 Dec 2026 | When a key has a true cluster, the median-chosen cluster is it in ≥ 99.8% of NCTC keys; keys with no majority cluster are few (median 24 per set) and the median picks the truth in about 30% of them | Step 3 (genome-position verdict, Addendum 5), 38 sets | results README |
| 15 Dec 2026 | Composed offsets drift with path length (NCTC 90th percentile 143 bp at 2 edges, 312 bp at 5) and across sets with sequencing error rate (ρ = 0.68), not read length | Step 3 D2–D3, 38 sets; descriptive Spearman | results README, "Across-chain drift" |
| 15 Dec 2026 | NCTC repeat content is not negligible: 1.4–10% of 32-mers repeated, longest exact repeat 1.5–13.3 kb per assembly | Step 3 repeat statistics, 38 assemblies | `step3_nctc_strata.csv` |

| 16 Dec 2026 | On edges at the right location, offset drift stays within one cluster gap: NCTC five-edge p90 310 bp (max 484 bp), 0 bp without errors | Stage 1, 38 NCTC sets, CIGAR truth | `evaluation/results/offset_validation/STAGE1_EDGES.md` |
| 16 Dec 2026 | False pairs (θ < 0.2) take 24.4% of the NCTC 5n budget (57% in *P. falciparum*); an oracle that removes them raises pair recall by a median 18.7% (13.2 pp) | Stage 2, frozen definitions | `STAGE2_RETRIEVAL.md` |
| 16 Dec 2026 | LexicHash's own key data (offset clusters, majority, padding) flags false-pair keys barely more often than true ones (NCTC 5.3% vs 3.2%) | Stage 2, C3 | `STAGE2_RETRIEVAL.md` |
| 16 Dec 2026 | About a quarter (26.3%) of reference-true NCTC pool pairs are opposite-strand pairs absent from the SJS truth | Stage 2 benchmark comparison | `STAGE2_RETRIEVAL.md` |
| 16 Dec 2026 | Within the 5n pool, the matching-mask count separates false from true keys (NCTC CV AUC 0.936 alone, rejecting 80% of false keys at a 10% true-key loss); with it in the model, B adds +0.006 AUC and +1.5 pp rejection | S6, 249 runs, read-disjoint CV | `SEPARATION.md` Addendum 2 |
| 16 Dec 2026 | Ranking the depth-14 universe by matching-mask count at the same 5n budget raises expected pair recall over MAXY by a median 9.3 pp on NCTC (36.3 pp on *P. falciparum*), at about 10× (108×) MAXY's collision volume; on HiFi and error-free data MAXY saturates at 32 and the gain is tie-breaking | Count-retrieval measurement, 249 runs | `COUNT_RETRIEVAL.md` |

## Hypotheses (not tested)

| Date | Hypothesis | What would test it | Status |
|---|---|---|---|
| 15 Dec 2026 | On the malaria reads, padding raises some keys' scores, including repeat-induced (false) keys | Count padded picks and raised keys on real data | Held (real data not approved) · **Tested 15 Dec:** 1–9 keys per seed enter the malaria pool only through padding; truth of those keys not separately judged |
| 15 Dec 2026 | Padding inflation, multi-cluster offsets and chain drift occur across the NCTC benchmark, not only in malaria | `evaluation/PLAN_offset_validation.md`, all 41 sets per data set | Held (proposed, not approved) · **Tested 15 Dec:** yes, in every NCTC set (see Confirmed) |
| 15 Dec 2026 | Repeat content in the NCTC genomes is low enough to ignore | Not to be assumed: measure it (plan 4.6) | Open · **Measured 15 Dec: rejected** (see Confirmed) |
| 15 Dec 2026 | The batch-46 "longest prefix" feature is partly inflated by padding | Same count, restricted to that feature | Held |
| 15 Dec 2026 | For most true keys, the true offset cluster holds a majority of matching masks | Per-key cluster shares on real data | Held (part of the deferred offset analysis) · **Partly tested 15 Dec:** no-majority keys are a median 24 per set; the share of true keys whose true cluster holds a majority was not computed as such |
| 15 Dec 2026 | Repeats attract picks across many masks (no analogue of MHAP's per-hash cap) | Synthetic repeat genome, or real data | Open · **16 Dec (literature only):** a published retrieval-time analogue exists, Shasta's `maxBucketSize` = 10; untested on LexicHash |
| 15 Dec 2026 | The end effect (selection drops candidates that run off the read end) costs a measurable share of true-pair masks | Synthetic overlap pairs near read ends | Open · **16 Dec, related:** in error-free simulations, the agreeing picks of true keys with 3–16 agreeing masks cover a median of only 0.02–0.18 of the implied overlap, so picks concentrate; whether at read ends was not examined |
| 15 Dec 2026 | At 2,000 reads, recomputing components is cheaper than a dynamic connectivity structure | Derived from bounds, constants ignored | Open |
| 15 Dec 2026 | The read-start pattern behind seed-3 mask 91 (a run of A then GAGAGA…, in a median 2.1% of reads' first 40 bases) is a remnant of the PacBio SMRTbell adapter | Align read starts to the adapter sequence | Open |
| 15 Dec 2026 | Opposite-strand overlaps missing from the NCTC truth change published NCTC scores | Re-score with a truth that includes them (outside the approved analysis) | Open — flagged for review only · **16 Dec:** pool-level size measured (26.3% of reference-true pool pairs); AUPRC not re-scored |
| 16 Dec 2026 | Prefix-tree node size at the matched depth separates false-pair keys from true-pair keys (not among the C3 signals) | Same kind of separation test as C3, on the stored Stage 2 tables (not authorized) | **Tested 16 Dec:** not by the fixed rules (Q2 NCTC median 0.554 / 0.607); it separates non-overlapping false keys better (Q1 0.687 / 0.799) — `SEPARATION.md` |
| 16 Dec 2026 | For repeat-induced keys, the agreeing picks cover only part of the overlap implied by the offset and do not reach the read ends | Same kind of separation test as C3, on the stored Stage 2 tables (not authorized) | **Tested 16 Dec:** yes by the fixed rules (Q2 NCTC median 0.736 / 0.729), but only for keys with ≥ 3 agreeing masks, and cross-validated ΔAUC over the existing fields is +0.006 — `SEPARATION.md` |
| 16 Dec 2026 | NCTC false pairs come mainly from low-copy repeats (which frequency cannot separate) rather than high-copy ones | Copy number per repeat on the references | **Measured 16 Dec: rejected** for the matched *y*-mer: ≥ 3 copies 58,046, 2 copies 3,513, 1 copy 5,558, 0 copies 17,865 of countable non-overlapping false keys (copies of the 20–32-mer, not of the whole repeat) |
