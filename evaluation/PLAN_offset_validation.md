# Plan: offset uncertainty, padding and chain drift on real data (PROPOSED — not approved, nothing run)

Written 15 Dec 2026 from the review of that day. Status: **held**. No step below runs until approved. Definitions are fixed here,
before any result, so they cannot be tuned to the data.

## 1. Decisions recorded from the review

1. **NCTC is the primary cohort; *P. falciparum* is a complementary stress test.** Malaria alone cannot show that a failure mode
   exists in general.
2. **All 41 NCTC data sets, reported one by one.** No single representative data set; no single pooled average as the headline.
3. **Two mechanisms are measured separately.**
   - *Within-pair ambiguity*: several offset clusters on one key (repeat copies, several matching blocks).
   - *Across-chain drift*: offsets that are each concentrated but disagree when composed over three or more reads.
4. **A mapper's primary alignment is not ground truth in repeats.** Placement ambiguity is carried into the truth (Section 4.4).
5. **Order:** NCTC audit → malaria stress test → comparison by strata → only then any decision on multi-cluster offsets or
   uncertainty-aware graph relations.

## 2. What exists and what does not (checked in the repository, 15 Dec 2026)

| Item | State | Source |
|---|---|---|
| 41 NCTC read sets | Exist (Spectral Jaccard Similarity repository, `filtered_fasta/`) | `evaluation/prepare_nctc.py` docstring |
| NCTC sequencing technology | **All PacBio** (NCTC collection; Baharav et al. describe their sets as PacBio reads) | Baharav et al. 2020, bioRxiv 10.1101/800581 |
| NCTC truth | **DALIGNER overlaps: read pair and overlap length only — no coordinates, no strand** | `prepare_nctc.py`; truth lines `i j a +` |
| NCTC strand mix | ≤ 1.5% opposite-strand true pairs in every set (pooled 0.3%) | `evaluation/README.md`, batch 12; `results/strand_composition.csv` |
| NCTC reference mappings | **Do not exist.** Would need the 41 assemblies and a mapping step | — |
| Malaria reads and truth | 2,000 PacBio RS II reads; minimap2 read–read truth with strand labels | batch 46 README, lines 259–263 |
| Malaria reference mapping | Exists: 3D7 (GCF_000002765.6), minimap2 2.31, `-x map-pb -c --secondary=yes -N 50 -p 0.5` | `results/batch49/README.md` lines 24–28 |
| Other technologies | Six real *E. coli* sets (PacBio HiFi; Nanopore 2D), ~1,000 reads each, reference-interval truth | `evaluation/README.md`, batches 21 and 29 |
| Padding base choice on NCTC | Swapping only the padding base (cyclic `m ^ 3` vs last-ranked) changed AUPRC by 0.0000 on all 41 sets | `results/mask_permutations/mask_permutations_summary.md` ("cyclic_permfmt") |

**Consequences for the review's list.**
- *Stratify by technology*: not possible **within** NCTC (one technology). The technology contrast needs the *E. coli* HiFi
  and Nanopore sets, if you want them included (Section 6, item 3).
- *Agreement with reference-derived offsets* on NCTC needs new reference mappings (Section 6, item 1).
- *Strand*: NCTC has almost no '−' pairs, so the '−' off-by-one and strand flips along chains can be tested only on malaria
  (and the *E. coli* sets).
- The existing padding-base result fits audit D3: changing the padding base does not change how often padding equals a real
  base. It does **not** measure how much padding inflates scores; that is item P2 below.

## 3. Settings (as in the benchmark)

500 cyclic masks, seeds 1–3, max_k 32, min_k 14, reverse complements on, pipeline pool α = 5. Picks recovered with
`evaluation/pf_groups/sketch_positions.cpp` (reference C++, unchanged).

## 4. Definitions (fixed before any result)

### 4.1 Padding (no truth needed)

- **P1.** Share of picks (row, mask) with fewer than 32 real bases (*t* = *L* − *p* < 32).
- **P2.** Share of keys whose MAXY differs from the real-base MAXY (*y* capped at min(*t*_A, *t*_B)), and the size of the change.
- **P3.** Keys in the top α·*n* by MAXY that would fall outside it with the real-base MAXY (and the reverse).

### 4.2 Offsets

Per (key, mask) with *y* ≥ 14: midpoint-coordinate label (*a*, *b*), *a* = ±1, with the '−' offset corrected by −1
(`literature/coordinate_map_and_lsh_log.md` 1.3). Offsets do not depend on *y* (its Addendum 1), so padded masks are kept here.

### 4.3 Within-pair ambiguity

- **Clusters.** Sort a key's offsets *b*; split wherever consecutive values differ by more than *g*. Primary *g* = 500 bp (the
  existing coherence window); sensitivity at *g* = 100 and 2,000.
- **A1.** Number of clusters with ≥ 2 masks, their sizes (masks) and spans (bp), per key.
- **A2.** Share of keys with ≥ 2 such clusters ("ambiguous keys").
- **A3.** Whether the median-chosen cluster is the true one (Section 4.4), on keys with and without a majority cluster (the
  majority lemma, `literature/mhap_median_and_dynamic_connectivity_log.md` A.2).
- **A4. Ambiguity without much sequencing error.** (i) On real reads: A2 restricted to pairs whose reference alignments have
  identity in the top quartile of their data set. (ii) **Control:** error-free reads simulated from each reference with the
  real read-length distribution and depth. Clusters there come from sequence (repeats, tie-breaking), not errors.

### 4.4 Truth with placement ambiguity

- **Placements per read.** All alignments from minimap2 (`-x map-pb -c --secondary=yes -N 50 -p 0.5`, as batch 49) covering
  ≥ 50% of the read. A read is **uniquely placed** if it has one such placement with MAPQ ≥ 30.
- **True offset set of a pair.** Every combination of placements of the two reads on one contig whose intervals overlap, each
  converted to a label (*a*, *b*).
- **Agreement.** A pick-implied offset agrees if it is within *g* of any member of the true set.
- **Two strata, always reported apart:** both reads uniquely placed; at least one read ambiguous. The primary alignment is never
  used alone.

### 4.5 Across-chain drift

- **Triangles.** Keys (*x*, *y*), (*y*, *z*), (*x*, *z*) all in the α·*n* pool, each with **one** cluster (so ambiguity is
  excluded by construction).
- **D1. Closure error.** Compose the two labels along *x*→*y*→*z* and compare with the direct *x*→*z* label: strand closure
  (parity must agree) and offset discrepancy in bp.
- **D2. Against truth.** On triangles of uniquely placed reads, the error of each composed and each direct label against the
  truth labels.
- **D3. Length dependence.** Along paths of 2–5 edges in the single-cluster subgraph, the error against truth as a function of
  path length (a random sample of paths per data set, fixed in advance: 1,000 per length, seed 1).

### 4.6 Strata (per data set)

Read length (mean and N50), estimated error rate (1 − alignment identity, from 4.4), repeat content (share of canonical 32-mers
of the reference that occur ≥ 2 times; longest exact repeat), GC content. Technology only across cohorts (Section 2).

## 5. Reporting

- One row per data set for every quantity (41 NCTC rows; malaria; any *E. coli* sets), with seeds 1–3 shown separately.
- Figures: each quantity against each stratum, one point per data set.
- A pooled summary only as a secondary line: median and range over data sets.
- No thresholds for "the problem is real" are set here; step 4 of the review (any algorithmic extension) is your decision after
  the results.

## 6. What needs your approval (in this order)

1. **NCTC references and mapping.** Obtain the 41 assemblies (Sanger NCTC 3000 / ENA; availability per data set to be checked
   first) and map each read set with minimap2 as in 4.4. Without this, only the padding items P1–P3 and the truth-free parts of
   4.3 and 4.5 (A1, A2, D1) can run on NCTC.
2. **The definitions in Section 4**, especially *g*, the 50% coverage and MAPQ 30 rules, and the triangle and path sampling.
3. **Whether to include the six *E. coli* HiFi and Nanopore sets** as the technology contrast.
4. **The error-free simulated control** (A4 ii).
5. **Where it runs.** Aqua is down from 17 to about 21 Dec; the reads are public, so this machine or your computer could run it.

Suggested split, if you approve only part: run P1–P3, A1, A2 and D1 on all 41 NCTC sets first (no references needed), then the
reference-based items once the assemblies are in.

---

## Addendum 1 (15 Dec 2026): approval, clarifications and implementation details — fixed before any run

**Approved** (review of 15 Dec 2026, on commit `275cbe6`): items 1–5 of Section 6, in the sequence below, for this validation
only. **Not approved:** any change to candidate retrieval, MAXY or coherence scoring; threshold tuning on observed results;
multi-cluster retrieval or graph algorithms; choosing a subset of data sets after seeing results. Any deviation forced by
implementation is documented here **before** it is acted on.

**Sequence.** (1) NCTC, no reference: P1–P3, A1–A2, D1 on all 41 sets. (2) NCTC references: provenance check per data set
(exact accession, same strain/isolate, completeness, mapping coverage); a set whose assembly cannot be matched confidently is
marked unavailable — no substitute assembly. Then mapping as in 4.4. (3) NCTC reference-based: A3–A4, D2–D3, uniquely placed and
ambiguous reads apart. (4) Error-free simulations and the six *E. coli* sets. (5) Malaria, reusing batch 49 mappings, with
attention to opposite strands and repeat-induced ambiguity. (6) Consolidated interpretation, per data set first.

**Clarifications adopted.**
- **A. Cluster chaining.** Clusters are single-linkage at gap *g*, so a cluster can span far more than *g*. Cluster **span** (max −
  min offset, bp) is a first-class output next to every cluster count. A cluster is not read as one precise placement.
- **B. Representative offset.** A single-cluster edge is represented by the **median** of its cluster's offsets (`numpy.median`:
  the mean of the two middle values for an even count — the same convention as the existing coherence code, `np.nanmedian`).
  Its span is recorded with it.
- **Masks are not replicates.** Mask counts are descriptive. No interval or test treats masks as independent observations;
  intervals, where given, are over data sets.
- **Cohort roles.** NCTC primary (41 sets); *E. coli* HiFi/Nanopore supplementary, reported per data set, differences not
  attributed to technology alone; malaria complementary stress test; simulated controls reported separately from real data.
- **Where.** The cloud workspace (2 CPUs, 7 GB). Read sets: Spectral Jaccard Similarity repository, commit `b8305f3`
  (`filtered_fasta/`, 41 sets, ~1,000 reads each).

**Implementation details (step 1).**
1. **Runs.** Per data set and seed 1–3: the C++ program of branch `sketch-speed` (byte-identical to the reference) with
   `--n_hash 500 --alpha 5 --max_k 32 --min_k 14 --seed s --mask_file` (reverse complements on), giving `sketches.txt` and the pool
   `pairwise_results.txt`. Picks from `evaluation/pf_groups/sketch_positions.cpp` with the same mask file; every recomputed value
   must equal `sketches.txt` (else the run is reported as failed, not repaired). `sketch_positions.cpp` gains one output,
   `len.bin` (read lengths after the program's own FASTA cleaning); nothing else in it changes.
2. **Key and pairing.** As in the existing code: per (key, mask) the row pairing with the larger *y* (ties: forward row of the
   lower read first). A read pair present in the pool with both strand labels is not a single edge: it is counted and excluded
   from triangles.
3. **Populations for A1–A2.** Primary: keys in the pipeline pool (the α·*n* pairs the program returns). Secondary: all keys with
   ≥ 2 matching masks (*y* ≥ 14). Both reported.
4. **Clusters with one mask** (singletons) are counted separately from clusters with ≥ 2 masks; A2 counts keys with ≥ 2
   clusters of ≥ 2 masks.
5. **Single-cluster edge (D1).** A pool key with ≥ 2 matching masks whose offsets **all** fall in one cluster at the given *g*.
   Keys with one matching mask are excluded from triangles and counted.
6. **Triangle closure.** Reads *x* < *y* < *z* (by index); labels lo→hi; compose (*x*→*y*) then (*y*→*z*) as
   (*a*₁*a*₂, *a*₂*b*₁ + *b*₂) and compare with (*x*→*z*): parity agreement, and |*a*₂*b*₁ + *b*₂ − *b*₃| in bp where parity
   agrees. All triangles are enumerated; if a data set/seed has more than 2 × 10⁶, a uniform sample of 2 × 10⁶ is drawn with
   seed 1 (and reported).
7. **P3 cutoff.** The pool's own tie-breaking order cannot be recomputed for real-base MAXY, so P3 is value-based: *c* = the
   MAXY of the α·*n*-th key in descending MAXY; report keys with MAXY ≥ *c* whose real-base MAXY < *c*, the number of keys tied
   at *c*, and how many actual pool keys have real-base MAXY < *c*.
8. **Strata available at step 1:** read count, mean and N50 read length, GC. Error rate and repeat content come with references
   (step 2) and are added then.
9. **Descriptive breakdown added before running (15 Dec 2026).** D1 and A2 are also reported by benchmark truth status: for A2,
   true vs false keys; for D1, the number of the triangle's three edges that are true pairs in the benchmark's DALIGNER truth
   (θ ≥ 0.2, as in `evaluation/lh_eval.py`; NCTC truth has no strand, so strand is ignored here). This uses the existing truth
   only as a label; it changes no definition. Closure error on triangles with false edges is not interpreted as drift.

## Addendum 2 (15 Dec 2026): step-2 provenance rules and mapping gate — fixed before any assembly is used

**Routes.** ENA's portal search API (metadata) and NCBI's genomes FTP (assembly FASTA and `assembly_report.txt`) are reachable
from the workspace; ENA's FASTA endpoint is not. minimap2 is the official 2.31-r1302 x64 release binary, as in batch 49.

**Provenance (per data set, recorded in a table before mapping).**
1. ENA: runs and assemblies whose `strain` is the data set's NCTC number (written with or without a space).
2. **Matched** only if there is exactly one PacBio sample for that strain in the NCTC 3000 study (PRJEB6403) and exactly one
   assembly in PRJEB6403 built on that same BioSample; NCBI's `assembly_report.txt` must name the same BioSample and strain.
3. Anything else (no assembly, several candidate assemblies or samples, a mismatch) → **unavailable**; no other assembly is used.
4. Limit: the SJS read headers carry no PacBio movie names, so the exact run cannot be confirmed from the reads; the match is at
   sample level, and the gate below checks it empirically.
5. Completeness recorded: assembly level, number of sequences, total length, GC.

**Mapping.** `minimap2 -x map-pb -c --secondary=yes -N 50 -p 0.5 -t 2 <assembly> <reads>` (as batch 49), PAF kept.

**Gate (applied to the mapping, before any step-3 analysis).** A matched data set stays in only if (i) ≥ 90% of its reads have a
primary alignment covering ≥ 50% of the read, (ii) the median identity of those primary alignments (matching bases / alignment
block length) is ≥ 0.75, and (iii) the read set's GC differs from the assembly's by ≤ 0.02. Failing any → unavailable, reported
with the values.

## Addendum 3 (15 Dec 2026): steps 3–5 implementation details — fixed before any step-3 result

**Found while preparing step 3 (code-established, recorded before use).** The SJS ground truths keep only DALIGNER alignments in
the same orientation (`Bacterial_pipeline_part2.py`, the `x[2] == 'n'` tests at its lines 125 and 148). The NCTC truth therefore
omits every opposite-strand overlap. The batch-12 finding "≤ 1.5% opposite-strand pairs" describes this truth, not the reads.
Consequences: in step 1's descriptive truth breakdown (Addendum 1, item 9), true opposite-strand overlaps count as false; the
reference truth of step 3 has no such restriction. Whether the benchmark's NCTC scores are affected is outside this plan and is
noted for review, not acted on.

**Step 3 (NCTC, reference-based).**
1. **Placements** (4.4): every PAF line (primary or secondary) covering ≥ 50% of the read. Uniquely placed: exactly one such
   placement, and it is primary with MAPQ ≥ 30. A placement maps read base *x* to genome position *G* = σ*x* + *c*
   (σ = +1: *c* = *t*_start − *q*_start; σ = −1: *c* = *t*_start + *q*_end − 1), ignoring indels.
2. **Truth label** of reads lo, hi with placements on one contig: *a* = σ_lo σ_hi,
   2*b* = *a*(*L*_lo − 1) − (*L*_hi − 1) + 2σ_hi(*c*_lo − *c*_hi) (midpoint convention, Section 4.2). For **pairs** (A3, D2) only
   placement pairs whose genome intervals overlap count; for **path endpoints** (D3) any two placements on one contig.
   Circular contigs are not unwrapped (overlaps across an origin are missed; noted).
3. **Agreement**: strand label equal and |offset − truth| ≤ *g*.
4. **A3.** Population: pool keys with ≥ 2 matching masks whose truth set is non-empty. The **median-chosen cluster** is the cluster
   containing the median of all the key's offsets (`numpy.median`); if that value falls between clusters, the nearer cluster.
   It is correct if its median agrees with a truth label. Reported for keys with and without a majority cluster (> half the key's
   masks), single-cluster vs ambiguous keys, and uniquely placed vs ambiguous strata. Pool keys with an empty truth set are
   counted apart (no true placement found).
5. **A4 (i).** Pair identity = mean of the two reads' primary-alignment identities; A2 is repeated on pool keys whose pair identity
   is in the top quartile of the data set's pool keys with both reads mapped.
6. **D2.** Triangles as in step 1 (same edges, each *g*) whose three reads are all uniquely placed: error of the composed label and
   of the direct label against the truth label of (*x*, *z*); parity errors counted apart.
7. **D3.** Paths of 2–5 edges in the single-cluster pool graph, through uniquely placed reads only, endpoints on one contig. Sampled
   by self-avoiding random walks from uniformly chosen uniquely placed reads with ≥ 1 such edge, seed 1, until 1,000 paths per
   length or 100,000 attempts; the number obtained is reported. Error of the composed label against the endpoints' truth label.
8. **Strata added**: error rate = 1 − median primary identity (gate table); repeat content = share of canonical 32-mers of the
   assembly occurring ≥ 2 times; longest exact repeat (either strand, 64-bit rolling hash, binary search on length).
9. **Opposite strands**: share of truth-overlapping read pairs whose placements are on opposite strands, per data set.

**Step 4 (controls).** Error-free reads: per available NCTC data set, the same number of reads with the same lengths (the real
lengths, in random order), start uniform within a contig (reads longer than the contig skipped and replaced), strand 50/50,
seed 1; truth from the simulated positions (exact). Steps 1 and 3 run unchanged on them, reported apart from real data. The six
*E. coli* sets of batch 29 are analysed as in steps 1 and 3 with their own reference truth (their reads' reference intervals).

**Step 5 (malaria).** The 2,000-read set with the batch-49 3D7 PAF (same placement rules as step 3), steps 1 and 3 unchanged,
seeds 1–3; opposite-strand results reported in full.

## Addendum 4 (15 Dec 2026): truth labels must account for indels — deviation recorded before the full step-3 run

**What prompted it.** A test of the step-3 code on one data set and seed (NCTC1080, seed 1; results seen) showed that the
Addendum 3 truth label, anchored at the alignment start and ignoring indels, is itself imprecise by roughly the amount being
measured: for single-cluster pool edges the direct label's error against that truth had a median of 149 bp, comparable to the
edges' own cluster spans. PacBio CLR reads carry many insertions, so a start-anchored map drifts along the read. This is an
implementation issue of the truth, not of LexicHash, and would confound A3, D2 and D3.

**Change (applies to steps 3–5).** Both truths are computed and reported; neither replaces the other.
1. **As planned** (Addendum 3 items 1–2): start-anchored labels. Reported unchanged, labelled `anchor`.
2. **Local CIGAR truth**, labelled `cigar`: each placement's CIGAR (`cg` tag, from `-c`) maps read positions to genome positions
   exactly within aligned blocks (positions inside an insertion take the nearest aligned base; positions outside the alignment
   are not mapped). A key's or edge's truth label is evaluated **at its own matched bases**: the cluster's representative mask
   (the mask whose offset is closest to the cluster median) gives a matched base *x*_lo in the lower read; its genome position
   is mapped into the higher read through that read's placement, giving the true *x*_hi, and so the true label
   *b* = *u*(*x*_hi) − *a*·*u*(*x*_lo) at that location.
   - A3: a cluster is correct if its median offset is within *g* of that local truth (any placement pair).
   - D2: composed and direct labels of (*x*, *z*) are both compared with the local truth at the direct edge's representative
     base in read *x*.
   - D3: the composed label is applied to the first edge's representative base in the path's first read; the truth is that
     base's genome position mapped into the last read. Paths whose last read does not cover that genome position are excluded
     and counted.
   - TSV-based sets (*E. coli*, simulations) have no CIGAR. Simulated reads are error-free, so the anchored label is exact there.
     For *E. coli* only the anchored (midpoint) truth exists; this is stated with their results.
3. Nothing else changes: populations, gaps, strata and sampling stay as fixed.

## Addendum 5 (15 Dec 2026): A3 verdict when the higher read does not cover the locus — recorded before the NCTC step-3 run

**What prompted it.** Reading the code against the first malaria and NCTC1080 outputs (results seen), the Addendum 4 rule for A3
treats a cluster as having *no truth* when the genome position of its lower-read base is not covered by the higher read. A
cluster that matched a **different copy** of a repeat, outside the reads' true overlap, falls exactly there — so it is dropped
instead of being counted wrong. That biases A3 upward. The reason is structural, not a result.

**Change.** A third A3 verdict, `gpos`, is added; the Addendum 4 verdict (`cigar`) and the anchored one stay in the tables.
- For the cluster's representative cell, map **both** matched bases to the genome through their own placements: *G*_lo from the
  lower read's base, *G*_hi from the higher read's partner base (for '−' keys the anti-diagonal partner).
- Correct if, for some placement pair on one contig, the strand relation matches the key's label and |*G*_lo − *G*_hi| ≤ *g*.
- Wrong if at least one placement pair maps both bases and none is correct.
- Unknown (excluded, counted) only if neither base pair can be mapped (a base in a clipped or unaligned part).
D2 and D3 are unchanged: they measure drift on edges whose local truth exists, and say so.

## Addendum 6 (15 Dec 2026): D3 audit after review — recorded before any stratified D3 number is computed

**What prompted it.** Review of the results (15 Dec): the error-free simulations give 0 bp triangle closure and 0 bp composed
two-edge error, yet anchored five-edge path errors of 10⁵–10⁶ bp. Reading the code (`step3_ref.py`, D3 block), before computing
anything new: D3 walks over **every** single-cluster pool edge between uniquely placed reads, and requires only that the two
endpoints lie on one contig. D1's "3-true" triangles keep only true pairs, and D2 keeps only triangles whose (*x*, *z*) pair
overlaps on the reference. So D3 paths, unlike D1 and D2, can pass through a **false edge** (two reads whose placements do not
overlap): such an edge carries the offset of a repeat copy elsewhere, and the composed label is then wrong by a genome distance.
This is a difference in the populations, which the plan did not state; the reported D3 tables mix the two.

**Audit (diagnostic only; no definition used for the reported results changes).**
1. **Edge support.** An edge is *reference-supported* if both reads' (unique) placements are on one contig and their intervals
   overlap by > 0 bp — the same test as `truth_labels(..., require_overlap=True)`. Otherwise *unsupported*.
2. **Stratified D3.** For every run already analysed (NCTC 38 × 3, simulations 38 × 3, *E. coli* 6 × 3, malaria 1 × 3), at the
   500 bp gap only, the **same** sampled paths (same code, same seed 1) are re-generated and each path is labelled *all edges
   supported* or *≥ 1 unsupported* (with the count). Anchored and CIGAR errors are tabulated per stratum. The pooled column of
   the original tables stays as it is; a pointer is added to it.
3. **Traces.** For sim_NCTC74 seed 1: the five worst and five randomly chosen five-edge paths, listing per read its index, contig,
   strand, start, end and length; per edge its label (*a*, *b*), pool key, span and support; the composed label recomputed by
   hand in exact fractions (not with `ovlib.compose`); and the anchored truth.
4. **Synthetic check of the conventions.** Five reads with known coordinates on a random genome, both strands: every pairwise
   label is derived by brute force from the coordinates (matching each base to its genome position), and composition along
   every path is compared with the direct label, exactly.
5. **Parity in error-free triangles.** The error-free D1 "3-true" triangles with a strand-parity failure (up to 18 per run) are
   listed with the key orientation of each edge and the reads' true strands.
Interpretation of the D3 results stays withheld until this audit is reviewed.
