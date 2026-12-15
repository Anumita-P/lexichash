# D3 audit: why error-free paths showed million-base errors (15 Dec 2026)

Prompted by the review of the offset validation. Procedure fixed beforehand in `evaluation/PLAN_offset_validation.md`,
Addendum 6 (committed `03c8e72` before any number below was computed). Code: `evaluation/offset_validation/d3_audit.py`.
Gap 500 bp throughout. Diagnostic only: no definition behind the committed tables was changed.

## Answer

The inconsistency is a **difference in the populations**. There is no fault in the coordinates, strands, contigs or composition.

- D1's "3-true" triangles keep only true pairs, and D2 keeps only triangles whose (*x*, *z*) reads overlap on the reference.
  D3 walked over **every** single-cluster pool edge between uniquely placed reads, so its paths could pass through an
  **unsupported edge**: two reads that do not overlap on the genome, joined by a key from a repeat copy elsewhere. That edge's
  offset is wrong by a genome distance, and so is every path through it.
- On error-free reads, paths whose edges are **all supported** are exact: 0 bp at the median and at the 90th percentile, for
  2 to 5 edges, in all 38 sets (at most 0.1% of paths above 500 bp in any set). Every million-base error is in a path with at
  least one unsupported edge.

## Checks

1. **Conventions (synthetic).** Five reads on one random contig, both strands. Each label was derived by brute force from the
   coordinates (base → genome position → base) in exact fractions.
   - The pipeline's label formula disagrees on 0 of 10 pairs.
   - The inverse rule (*a*, −*ab*) disagrees on 0 of 20 ordered pairs.
   - Composing along all 480 paths of 1 to 4 edges disagrees with the direct label on 0 of them.
2. **Reproduction.** The audit regenerates the D3 paths with the same code and seed. In all 249 runs (NCTC 114, simulations
   114, *E. coli* 18, malaria 3), the pooled anchored 90th percentile matches the committed table exactly at every path length.
3. **Traces** (`d3_trace_sim_NCTC74_s1.md`). Ten five-edge paths from sim_NCTC74, seed 1: the five worst and five random. Each
   lists the reads (contig, strand, start, end) and, per edge, the key label, its support and the true label.
   - The hand composition in exact fractions equals the pipeline's to the base in all ten.
   - Every path with an error contains at least one unsupported edge. The worst (4.27 Mb) has three, for example reads 51 and
     749, which lie 1.63 Mb apart.
   - The random paths whose edges are all supported have 0 bp error.
   - Every supported edge's key label equals its true label exactly.

## Effect on the reported results

Share of sampled paths with at least one unsupported edge, median (range) over data sets:

| Cohort | 2 edges | 5 edges |
|---|---|---|
| NCTC (38) | 12% (5–20%) | 25% (13–39%) |
| Error-free simulations (38) | 14% (3–47%) | 29% (4–83%) |
| *E. coli* (6) | 3% (0–9%) | 6% (0–14%) |
| *P. falciparum* (1, three seeds) | 8–12% | 18–38% |

- **NCTC CIGAR drift (the figures quoted in the README) is essentially unchanged.** A path through an unsupported edge rarely
  reaches the CIGAR judgement, because its last read seldom covers the starting locus. Of a median of about 250 such five-edge paths
  per set, 233 are excluded as uncovered and 16 are judged.
  - Restricted to all-supported paths, the CIGAR 90th percentile is 144, 208, 259 and 311 bp for 2, 3, 4 and 5 edges. The
    reported values were 143, 210, 256 and 311 bp.
  - Paths above 500 bp at 5 edges: 3.5% in both.
- **Anchored D3 values must not be read as pooled.** That covers the NCTC and simulation tables and the *E. coli* figures in the
  README. All-supported anchored 90th percentile at 5 edges:
  - *E. coli* HiFi: 12.5–16 bp (the README said 13–22 bp).
  - *E. coli* Nanopore: 511–614 bp (the README said 570–860 bp). This still includes indel drift in the midpoint-anchored truth.
  - Error-free simulations: 0 bp (the tables show up to 3 Mb).
- ***P. falciparum*: "supported" is not "correct".** Among all-supported paths, 24–44% (by seed and length) have a strand-parity
  error against the anchored truth. So many edges join reads that do overlap, but through a key from another copy on the
  opposite strand. The malaria CIGAR drift values (563–1,468 bp at 5 edges) therefore mix drift with wrong-locus edges between
  overlapping reads, and this audit cannot separate them.
- **D2 was not audited.** Its (*x*, *z*) pair must overlap, but its (*x*, *y*) and (*y*, *z*) edges are not checked, so its
  composed error can include an unsupported edge. This lies outside Addendum 6.

## Parity failures in error-free triangles

In 7 of the 38 simulated sets, 61 "3-true" triangles, all seeds combined, have a strand-parity failure
(`d3_audit_sim_parity_triangles.csv`).
- Every one has exactly **one** wrong-strand edge. That edge's reads do overlap (111–7,166 bp, median 846 bp), but their only
  pool key comes from a copy on the opposite strand elsewhere. There are 46 distinct such edges.
- A "true" pair (overlapping reads) can therefore carry a wrong-locus edge. Closure is computed only on parity-consistent
  triangles, which is why positional closure stays at 0 bp while parity fails.
- The same caveat applies to the NCTC D1 "3-true" figures: "true" means the reads overlap in the benchmark truth, not that the
  edge's key is at the overlap.

## What this leaves open (not done; needs a decision)

To measure drift alone, each edge would need a per-edge locus verdict, for example the genome-position verdict of Addendum 5 on
the edge's representative cell. D2 and D3 would then be split by "every edge locus-correct". That would also settle the malaria
question above and the D2 point.
