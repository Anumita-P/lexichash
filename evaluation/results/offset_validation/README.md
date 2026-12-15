# Offset validation: padding, within-pair ambiguity and chain drift (15 Dec 2026)

Plan and every definition: `evaluation/PLAN_offset_validation.md` (Section 4 and Addenda 1–5, each committed before the results
it governs). Code: `evaluation/offset_validation/`. Per-data-set tables (seeds 1 / 2 / 3 side by side, pooled values
secondary): `per_dataset_results.md`. Figure: `fig_offset_validation.png`.

**Scope kept.** Nothing here changes retrieval, MAXY or coherence scoring, thresholds or the data sets. Pooled numbers below are
the median and range over data sets of each set's mean over seeds; masks are never treated as replicates. Associations across
data sets are descriptive Spearman correlations (data sets as units, no multiplicity correction) and were not pre-registered.

## What ran

| Cohort | Sets | Seeds | Truth |
|---|---|---|---|
| NCTC, no reference (step 1) | 41 | 1–3 | none (benchmark DALIGNER truth used only as a descriptive label) |
| NCTC, reference-based (steps 2–3) | 38 of 41 passed the fixed provenance and mapping gate | 1–3 | minimap2 placements on the matching NCTC 3000 assembly; anchored and CIGAR-local truth |
| Error-free simulations (step 4) | 38 (one per available NCTC assembly) | 1–3 | exact simulated positions |
| *E. coli* HiFi and Nanopore (step 4) | 6 | 1–3 | reference intervals (midpoint-anchored only) |
| *P. falciparum* (step 5) | 1 (2,000 reads) | 1–3 | batch-49 3D7 mapping, regenerated identically (5,512 alignments, 3,738 primary, 1,770 secondary, 4 inversion — as in batch 49) |

All 41 NCTC read sets matched an NCTC 3000 assembly built on the same BioSample as their PacBio runs (`step2_provenance.tsv`).
The gate (`step2_gate.tsv`) excluded NCTC4450 and NCTC4672 (86% of reads with a primary alignment over ≥ 50% of the read; rule
90%) and NCTC5052 (read GC 0.538 vs assembly 0.564; rule ≤ 0.02 — 99.3% of its reads map, so it fails on GC alone). No other
assembly was substituted.

**Value checks.** Every recomputed pick value equalled the program's own sketch (0 mismatches in 123 NCTC runs); every pool key
was recovered; PAF read lengths matched the program's read lengths in all sets. An independent re-derivation on 150 sampled
NCTC1080 pool keys (fresh code, no shared functions) found 97.9% at the true locus against the pipeline's 96.2% (same set and
seed; sampling error about 1.2 points).

## Deviations, each recorded before the results it affects

1. **The NCTC ground truth omits opposite-strand overlaps (Addendum 3).** The SJS pipeline keeps only same-orientation DALIGNER
   alignments. Placements on the references show that 21–41% (median 32%) of overlapping, uniquely placed read pairs are on
   opposite strands in the 38 sets. The batch-12 statement "≤ 1.5% opposite-strand pairs" describes the truth file, not the reads
   (pointer added in `evaluation/README.md`). How this affects benchmark scores is outside this plan and is not evaluated here.
2. **Truth labels must account for indels (Addendum 4).** The planned start-anchored truth drifts with the read's indels: an
   edge's own label disagreed with it by a median of 149 bp on the test set. A CIGAR-based local truth was added; with it the
   direct-label error is 0 bp at the median and 4.5 bp at the 90th percentile (median over sets). Both truths are in the tables.
3. **A3 verdict (Addendum 5).** The Addendum-4 rule dropped clusters whose locus the other read does not cover — exactly where a
   repeat copy outside the true overlap would fall. The `gpos` verdict judges both matched bases on the genome. All three
   verdicts are in the tables; the text below uses `gpos`.
4. Two code faults found and fixed during the run, before final numbers: the repeat statistic mishandled contigs shorter than a
   hash level (step 3 was rerun for all sets and for malaria), and a shell `tail` call in two wrappers (no effect on results).

## Findings

### Padding (P1–P3): rare, but it puts false keys into the pool under one mask set

- 0.11–0.32% of picks run into padding (all 41 sets).
- Keys that reach the top-5*n* cutoff only through padding: seed 1 median 0 (max 4), seed 2 median 4 (max 40), **seed 3 median
  32 (max 184 of 5,005 pool keys, NCTC3046, where 3.7% of pool keys have a padding-raised MAXY)**.
- **Cause, traced.** One seed-3 mask (index 91, stored as `01313121121121100222221002311002`) is the top contributor in 36 of
  41 sets. Its picks fall on a sequence at the very start
  of reads (a run of A followed by GAGAGA…, read on the reverse-complement row), so many unrelated reads share the same ≥ 15 real
  bases and then identical padding, giving *y* = 32 (audit case D2 a). Reads whose first 40 bases carry that pattern: median 2.1%
  of a set (0.3–8.7%). The pattern resembles the ends of the PacBio SMRTbell adapter; that identification is a **hypothesis**.
- Error-free simulated reads from the same genomes: median 0 such keys (max 4). The effect comes from read-end sequence, not
  from the genomes.

### Within-pair ambiguity (A1–A3): present without sequencing errors; the median nearly always picks the true cluster

- Pool keys with ≥ 2 offset clusters (500 bp gap): NCTC median 3.8% (1.0–9.8%); true keys 4.1%, false keys 3.4%. Sensitivity:
  17.8% at a 100 bp gap, 1.3% at 2,000 bp — the count depends strongly on the gap, so cluster spans are reported with it: median
  span 127 bp, 90th percentile 449 bp, largest 1.4–3.2 kb per set.
- **Error-free reads from the same genomes also produce it**: median 5.4% (0.8–25.7%), with spans of 0–3 bp. Sequence alone
  (repeats and tie-breaking) creates several placements. Across sets, real and error-free ambiguity correlate (ρ = 0.72); ambiguity
  barely tracks the 32-mer repeat share (ρ = 0.21 real, 0.33 error-free) or sequencing error rate (ρ = −0.13).
- **A3 (uniquely placed reads, genome-position verdict).** Of pool keys with ≥ 2 matching masks, a median 91% (53–97%) have a cluster at the
  true locus; the rest have none (false candidates). When a true cluster exists, the median-chosen cluster is it in 99.98% of keys
  (99.8–100%), and in 99.7% of ambiguous keys. Keys with **no majority cluster** are few (median 24 per set) and different: only 33%
  of them have a true cluster at all, and the median picks it in 30% — as the majority lemma predicts, without a majority the
  median follows cluster order, not truth.
- A4 (i): among pairs in the top quartile of alignment identity, 2.4% of keys are ambiguous vs 3.9% for the rest — fewer, not none.

### Across-chain drift (D1–D3): small per edge, grows with path length, tracks error rate

*[Extended: Stage 1, 16 Dec 2026 — `STAGE1_EDGES.md`. On edges at the right location only, NCTC five-edge p90 is 310 bp (212–484) and no set exceeds 500 bp; *E. coli* now has CIGAR truth (HiFi 7–11 bp, Nanopore 224–247 bp at five edges).]*

*[Qualified: D3 audit, 15 Dec 2026 — `D3_AUDIT.md`.]* D3 paths could pass through edges whose reads do not overlap on the genome; the NCTC CIGAR values below are unchanged when such paths are removed (311 bp at 5 edges), but anchored D3 values in the tables are not to be read pooled, and D2 was not audited.


- D1 (no reference), triangles whose three edges are true pairs: closure discrepancy median 33 bp, 90th percentile 156 bp; above
  500 bp in 0.4%. Parity (strand) failures 0.5% of all triangles. Error-free reads: 0 bp.
- D2 (CIGAR truth): an edge's own label is exact (median 0 bp, 90th percentile 4.5 bp); a label composed over two edges is off by
  a median 41 bp (90th percentile 177 bp; > 500 bp in 0.8%).
- D3 (paths through uniquely placed reads, endpoint covering the locus): the 90th-percentile error grows from 143 bp (2 edges) to
  312 bp (5 edges); at 5 edges 3.5% of paths are off by more than 500 bp (1.1–9.6%). About half of the sampled 5-edge paths end in a
  read that does not cover the starting locus and are excluded (counted in the tables).
- Across sets, drift tracks the sequencing error rate (5-edge p90: ρ = 0.68; 2-edge composed p90: ρ = 0.64), not read length
  (ρ = 0.01). Drift is a separate mechanism from ambiguity: it is measured only on single-cluster edges.

### Supplementary cohorts

- ***E. coli* HiFi** (3 sets): ambiguity 0.2–2.1%, cluster span median 4 bp, triangle closure median 1 bp (90th percentile 5–6 bp),
  5-edge path p90 13–22 bp *[Qualified: D3 audit, 15 Dec 2026 — `D3_AUDIT.md`.]* (all-supported paths: 12.5–16 bp); the median picks the true cluster in 99.8–100% of keys. ***E. coli* Nanopore** (3 sets): ambiguity
  0.4–2.5%, span 112–119 bp, closure median 33–35 bp (p90 123–135 bp), 5-edge path p90 570–860 bp *[Qualified: D3 audit, 15 Dec 2026 — `D3_AUDIT.md`.]* (all-supported paths: 511–614 bp), median correct 95–96%. Their truth is midpoint-anchored only, so error against truth includes indel drift (direct-label median
  about 100 bp for Nanopore). Organism, depth and platform all differ from NCTC; differences are not attributed to technology alone.
- ***P. falciparum*** (error rate 0.117; 11.1% of 32-mers repeated; longest exact repeat 23.7 kb; 48% of overlapping pairs on
  opposite strands): ambiguity 9–13% of pool keys (true keys 23–26%), above every NCTC set. Only 43–58% of uniquely placed pool
  keys have a true cluster (more false candidates), but when one exists the median picks it 99.5–99.8% of the time (98.8–100% for
  ambiguous keys). Drift is larger than in any NCTC set: 90th-percentile path error 232–270 bp at 2 edges and 563–1,468 bp at
  5 edges across seeds; composed-label p90 260–364 bp. *[Qualified: D3 audit, 15 Dec 2026 — `D3_AUDIT.md`.]* These mix drift with wrong-locus edges between overlapping reads (24–44% of all-supported malaria paths have a strand-parity error). Padding: 1–9 keys per seed enter the pool only through padding.

## What this does and does not say

- **Established here (per data set):** padding can push false keys into the pool, through one mask meeting a shared read-start
  sequence; several placements per read pair occur in every cohort, including error-free reads; the median picks the true cluster
  when the true one is the majority; composed offsets drift with path length in step with the error rate.
- **Not established:** that the read-start sequence is adapter; whether any of this changes benchmark AUPRC; whether opposite-strand
  overlaps missing from the NCTC truth change published NCTC scores. These are open and were not part of the approved analysis.
- **No algorithmic conclusion is drawn here.** Step 4 of the review (whether multi-cluster offsets or uncertainty-aware graph
  relations deserve an algorithm) is yours to decide from these tables.

## Files

- `step1_per_dataset_seed_gap.csv` — P1–P3, A1–A2, D1 for 41 NCTC sets × 3 seeds × gaps 500/100/2000.
- `D3_AUDIT.md`, `d3_audit_by_edge_support_{nctc,sim,ecoli,malaria}.csv`, `d3_trace_sim_NCTC74_s1.md`, `d3_audit_sim_parity_triangles.csv` — the D3 audit (Addendum 6).
- `step3_nctc_per_dataset_seed_gap.csv`, `step3_nctc_strata.csv` — A3, A4 (i), D2, D3 and strata for 38 sets.
- `step2_provenance.tsv`, `step2_gate.tsv` — assembly provenance and the mapping gate for all 41.
- `step4_sim_*`, `step4_ecoli_*`, `step5_malaria_*` — the same quantities for the other cohorts.
- Not committed (regenerable, large): per-key and per-triangle tables, PAF mappings, assemblies, run directories.
