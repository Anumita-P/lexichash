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
