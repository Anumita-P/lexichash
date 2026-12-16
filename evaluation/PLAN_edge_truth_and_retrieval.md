# Plan: one bounded cycle — edge truth, retrieval consequence, then go/no-go (16 Dec 2026)

**Status: approved 16 Dec 2026 with four amendments (Amendments, end of file), which override the text above where they differ.
Stage 1 may run. Stage 2 waits for one decision: the pair-truth definition (Amendment 0).** The decision thresholds in Stage 3 are fixed here, before any
Stage 1 or Stage 2 number exists, and are yours to change before approval.

**Feasibility: high.** Every input exists for the same runs as the offset validation (NCTC 38 × 3 seeds, error-free simulations
38 × 3, *E. coli* 6 × 3, *P. falciparum* × 3), except a ranking beyond the 5*n* pool. One rerun per run with a 20*n* budget
(same masks, seed, settings) supplies that. Tested on NCTC1080 seed 1: 2 s per run, masks file untouched; every key down to
MAXY 16 is present; its 4,724 keys above the pool's cutoff level (28) are exactly the pool's. The pool took an arbitrary 291 of
the 441 keys at level 28, so tie order within a level is arbitrary, and the plan uses expected values over it.

**Cost:** about 250 reruns (well under an hour on the cloud workspace) plus analysis. Nothing is changed in LexicHash. Reruns
write to new folders; the existing runs are not touched.

**Boundary (unchanged):** no change to retrieval, MAXY or coherence scoring, thresholds or the data sets. The "oracle" pools in
Stage 2 are measurements of an upper bound, not proposed methods.

## Stage 1: per-edge location truth

1. **Edge categories.** Each single-cluster pool edge (as in D1–D3) gets one category. The verdict uses the Addendum-5 genome-position
   test, with tolerance 500 bp, on the edge's representative cell, the cell nearest its cluster median.
   - *locus-correct*: both matched bases fall at the same genome position on the same contig, with the right strand relation.
   - *wrong-location, overlapping*: the reads overlap on the reference, but the matched bases do not fall at the same position.
   - *non-overlapping*: the reads' placements do not overlap (Addendum 6).
   - *unknown*: a read is not uniquely placed, or a matched base lies outside the read's aligned blocks.
   - How the genome position is found: NCTC and malaria from the CIGAR. Simulations from the exact simulated coordinates.
     *E. coli* from the read interval (linear); its verdict is marked approximate.
2. **Re-split, same samples.** The same D1 triangles and D2/D3 sampled paths (same code and seed), split by "every edge
   locus-correct" against the rest. D2 gets the edge check that Addendum 6 left out. Drift is then read **only** from all-locus-correct
   triangles and paths: CIGAR truth where it exists, exact truth for simulations, anchored truth for *E. coli*.
3. **Outputs per data set:** share of edges in each category; closure and parity for D1; D2 and D3 errors (p50, p90, share > 500 bp)
   by path length for all-locus-correct paths. The parity-failure triangles of the D3 audit are re-checked under the new verdict.

## Stage 2: retrieval consequence

1. **Pair truth.** A pair is *true* if both reads are uniquely placed (as before) on one contig and their placements overlap by
   **≥ 1,000 bp**. The SJS pipeline runs `HPC.daligner` with no `-l` (`Bacterial_pipeline_part2.py` line 65), so DALIGNER's default minimum
   alignment length applies. 1,000 bp is that default as I recall it; it is checked in DALIGNER's own documentation before the run. Sensitivity: > 0 bp. Both strands count. A pair with a read that is not uniquely placed is
   *unjudged* and never counted as a negative. The SJS truth (same strand only) is reported beside it on the same pool, which gives
   the pool-level part of the opposite-strand question.
2. **Pool composition.** Each of the 5*n* pool keys falls into one class:
   - true pair, locus-correct (median-chosen cluster, Addendum-5 verdict);
   - true pair, wrong-location evidence;
   - false pair, padding-only (P3);
   - false pair, other;
   - unjudged.

   The share of the budget in each class is reported. A wrong-location key on a true pair costs no pair recall; it matters only
   for offsets and for coherence scoring, and is reported for that reason.
3. **Displacement, oracle upper bound.** The pool loses every false-pair key and is refilled to the same 5*n* from the 20*n*
   ranking, in MAXY order, skipping false pairs. The first refill draws on the unused keys of the cutoff level. Within a tied level,
   the expected number of true pairs gained over tie order is used, not one arbitrary order.
   - Reported: pair recall (denominator: all true pairs among uniquely placed reads) for the original pool, the oracle pool, and
     an oracle that removes **only** padding-only keys.
   - As a ceiling: recall of the whole 20*n* list.
4. **Neighbourhood contamination.** In the graph whose edges are pool keys, every false-pair key that joins two different connected
   components of the true-pair-only pool graph is counted. Reported: the count, and the size of the largest component before and
   after adding false-pair keys.
5. **Is there a signal LexicHash already holds?** Among false-pair pool keys and true-pair pool keys, the share that its own data
   marks: ≥ 2 offset clusters, no majority cluster, or padding-only. Reported as a 2 × 2 table per data set. No classifier is fitted.

## Stage 3: decision (thresholds fixed now)

Per data set first; "NCTC" below means the median NCTC set and the count of sets meeting a condition.

**Repeat-aware candidate retrieval** is the central contribution if all three of these hold:
- **C1, budget:** false-pair keys take ≥ 10% of the 5*n* budget in the median NCTC set, and in *P. falciparum*.
- **C2, recall:** the oracle pool raises pair recall by ≥ 5% relative in at least 19 of 38 NCTC sets, in *P. falciparum*,
  and in at least one *E. coli* technology.
- **C3, signal:** at least half of false-pair pool keys are marked by Stage 2, item 5, while true-pair keys are marked at less than
  half that rate.

If C1 or C2 fails, retrieval is not limited enough by false pairs to justify that direction. The next step is then the earlier
candidate-selection direction: which pairs to retrieve, using positional coherence and the global budget.

The graph or uncertainty-propagation direction stays secondary unless locus-correct five-edge paths show **p90 > 500 bp in at
least 19 of 38 NCTC sets**. Below that, drift on correct edges is within one cluster gap and is not a target.

Whichever way it goes, the cycle ends with the decision. No further diagnostic stages are added to it.

## Order and reporting

1. Stage 1 runs first. Its results are reported before Stage 2 starts, but they do not change Stage 2's definitions.
2. Stage 2 runs second.
3. A one-page decision note follows: each criterion as met or not met, per data set, with the evidence.

Deviations forced by implementation are recorded in a dated addendum before proceeding, as before.

## Your decisions

- **Overlap threshold for a true pair:** ≥ 1,000 bp, with > 0 bp as sensitivity. A lower primary threshold counts short overlaps
  that no method retrieves as misses.
- **C1–C3 and the drift threshold:** set above. They decide the outcome, so change them now if they are not the ones you want.
- ***E. coli* verdict:** approximate (no CIGAR in the provided truth). Mapping the *E. coli* reads with minimap2 instead would give
  CIGARs but adds a mapping step; the default keeps the provided truth.
- **Malaria:** one data set, so it can confirm or block C1 and C2 but not carry the decision alone.

## Deliverables

- Stage 1: per-data-set table of edge categories and drift on locus-correct paths, plus the re-checked parity triangles.
- Stage 2: per-data-set pool composition, recall (original, oracle, padding-only oracle, 20*n* ceiling), bridge counts, and the
  2 × 2 signal tables.
- A decision note scoring C1–C3 and the drift threshold.

**Left out:** any new retrieval method, a re-scored benchmark AUPRC, and threshold tuning.

## Amendments (16 Dec 2026, written before any Stage 1 or Stage 2 result)

**A0. Pair truth: the 1,000 bp threshold is not confirmed; Stage 2 waits for a decision.** The approval kept ≥ 1,000 bp "if
DALIGNER documentation confirms that it matches the truth-generation threshold". It does not:
- The SJS pipeline runs `fasta2DB` and `HPC.daligner` with no options (`Bacterial_pipeline_part2.py` lines 55, 65) and no
  recorded DALIGNER version. DALIGNER's default minimum alignment length is 1,000 bp in the 2014–2016 releases (man page,
  Debian `daligner.c` 2016) and 1,500 bp in the later PacBio v1.0 build.
- More to the point, that length is only a floor for which alignments are found. The benchmark's true pair is defined by
  θ = a / (l1 + l2 − a) ≥ 0.2 (`lh_eval.py`, as in the LexicHash paper; the *E. coli* truth uses the same θ ≥ 0.2).
- Proposed instead: primary pair truth = reference-overlap θ ≥ 0.2, computed from unique placements exactly as `simulate_reads.py`
  and `prepare_long_reads.py` do. Sensitivity: overlap ≥ 1,000 bp and overlap > 0 bp. For reads of about 10 kb, θ ≥ 0.2 needs
  an overlap of about 3.3 kb, so it is stricter than 1,000 bp, and it is the definition all earlier AUPRC results used.
- No Stage 2 number is computed until this is decided.

**A1. *E. coli* truth made comparable.**
- The reference is the one the *E. coli* truth was built on: GCF_000005845.2 (MG1655, NC_000913.3), fetched from the NCBI genomes
  FTP and checked against its `md5checksums.txt`.
- The six read sets are mapped with the NCTC command, `minimap2 -c --secondary=yes -N 50 -p 0.5`, with the technology preset
  (`map-hifi`, `map-ont`) as in `prepare_long_reads.py`.
- They then get the same unique-placement rule (one placement covering ≥ 50% of the read, MAPQ ≥ 30) and the same mapping gate
  as Addendum 2. GC is not applicable, because the reads are windows of the reference.
- *E. coli* then uses the CIGAR verdict like NCTC. If a set fails the gate, or mapping cannot be done, that set is descriptive
  only and is removed from C2.

**A2. Retrieval unit.**
- A **key** is one line of `pairwise_results.txt`: (read *i*, read *j*, orientation). A **pair** is the unordered (*i*, *j*);
  one pair can hold up to two keys, one per orientation.
- Budget occupancy counts keys. Recall counts distinct pairs.
- True, false and unjudged are properties of the pair (from placements), so every key of a pair has its class. Locus-correct
  versus wrong-location is a property of the key.
- The false-pair oracle removes the keys of false pairs only. Unjudged pairs stay.
- A pair counts as newly recovered only if none of its keys was in the original pool.

**A3. Oracle, ties and denominators.**
- **Variants, each reporting pair recall and key occupancy by class:**
  - the original pool;
  - the false-pair oracle;
  - the padding-only oracle (removes the keys that reach the pool only through padding, the P3 keys, and refills);
  - the whole 20*n* list (pair recall only).
- **The original pool** is reported both as written by the program and as expected, best and worst over tie order at its cutoff
  level, because the program's choice within that level is arbitrary.
- **Refilling.** Each oracle keeps all eligible keys of the levels above its refill level, then fills the remaining *k* slots
  from the *m* eligible keys of the next level, going down a level when one is used up.
  - The expected recall gain is computed after deduplication. A not-yet-covered true pair with *r* eligible keys in that level
    is covered with probability 1 − C(*m* − *r*, *k*) / C(*m*, *k*).
  - Best bound: one key per new true pair first. Worst bound: keys of false, unjudged and already-covered pairs first.
  - A refill that would need a level the 20*n* list does not hold completely is flagged.
- **Denominator:** every pair of uniquely placed reads that meets the pair truth, computed from all placements (not from the
  ranking), so that the 20*n* ceiling is not inflated.

**A4. Decision criteria made unambiguous.**
- **C1:** the median across the 38 NCTC per-set false-key budget fractions (each set = mean over seeds). All 38 values are
  reported, plus *P. falciparum*.
- **C2:** gated on the expected relative gain (≥ 5%). The absolute gain (percentage points) and the best and worst bounds are
  reported beside it. The *E. coli* condition is per technology: the median of that technology's three windows meets ≥ 5% for
  HiFi or for Nanopore, among the sets that pass A1.
- **C3:** diagnostic, not a gate. Met when the flag rate among false-pair keys is ≥ 50% and the flag rate among true-pair keys is
  less than half the false-pair rate.
- **Drift threshold:** NCTC five-edge paths whose edges are all locus-correct, CIGAR truth only. The number of judged paths is
  reported beside every p90. My addition: a set counts toward 19 of 38 only if each seed has ≥ 50 such judged paths; otherwise it
  is marked insufficient.
- **Three outcomes:** the decision note states one of them.
  1. Repeat-aware retrieval: C1 and C2 met.
  2. Positional-coherence selection: C1 or C2 not met, and the earlier candidate-selection evidence still supports it.
  3. Neither is convincing.

  The third remains a permitted outcome; no result is forced.
- **After the decision note,** this diagnostic line stops. The next phase is algorithmic alternatives and literature novelty.

## A0 resolved (16 Dec 2026, approved; frozen before any Stage 2 number is computed)

**Pair truth, primary.** θ ≥ 0.2, with the exact `lh_eval.load_true_pairs` formula θ = a / (l_i + l_j − a), where l is the
read length in the FASTA (checked equal to the lengths the runs used). For reference placements, *a* is supplied the way every
earlier reference truth in this repository supplies it (`simulate_reads.py`, lines 20–24, and `prepare_long_reads.py`):
- o = max(0, min(e_i, e_j) − max(s_i, s_j)), from the two reads' unique placements on one contig;
- a = o · mean(l_i / span_i, l_j / span_j), with span the placement's reference interval.

No aligned-block lengths and no other formula. Both strands count. The unique-placement requirement is unchanged, and pairs with
a read that is not uniquely placed are **unjudged**, never false.

**Sensitivity, reported separately and labelled as such:** a ≥ 1,000 bp (same *a*), and o > 0 bp. The 1,000 bp analysis answers how
sensitive the conclusions are to a less stringent criterion; it is not a statement about DALIGNER's historical default.

**Computational details fixed now:**
- The budget B is the pool's own size (its line count).
- Levels are MAXY values; the original pool's partial level is its cutoff level *c*, and the 20n run must hold every key at *c*
  and below as far as any refill reaches (flagged if not).
- The relative gain for C2 is E[recall, oracle] / E[recall, original] − 1. Both are expected values over tie order at their
  partial level.
- C3 flags are taken from the step-1 key table at gap 500 (`n_clusters_ge2 ≥ 2`; padding-only = in pool with `maxy_real < c`)
  and from the clusters (no majority = largest cluster ≤ half the key's masks).
- The key-level locus class of a true pair's key is the genome-position verdict on its median-chosen cluster, as in A3
  (Addendum 5). It is descriptive only.
- The SJS truth (NCTC) and the paper's truth (*P. falciparum*, `data/p_falciparum/ground_truth.txt`, reads identical by md5)
  are read with `lh_eval.load_true_pairs` and reported beside the reference truth on the same pools.

## Addendum A5 (16 Dec 2026): tie order is not random in *E. coli* — recorded after the Stage 2 numbers were computed

**What was found.** A3 assumed the program's choice within its cutoff level is arbitrary. For NCTC and *P. falciparum* the pool as
written matches the expected value over tie order: median difference +0.03 pp, at most +3.1 pp, in NCTC. In *E. coli* it does not:
- the whole pool lies inside one tied level (e.g. 4,940 of 14,640 keys at MAXY 32);
- the reads are numbered in reference order (Spearman ρ = 1.00 between read index and start);
- the program's read-index tie order therefore favours neighbouring reads: written recall 0.52–0.69 against 0.32–0.53 expected.

The error-free simulations show the same gap (written above expected in 79 of 114 runs), with reads in random order (ρ = −0.03).
The cause there was not examined; the simulations are descriptive only.

**Consequence and handling (no change to the gate).**
- C2 stays as frozen: expected against expected, the same tie rule on both sides.
- Beside it, for every data set, the gain of the oracle (expected) over the pool **as written** is reported as a conservative check.
- The decision note states whether any conclusion depends on which baseline is used. It does not for NCTC and *P. falciparum*.
  For *E. coli* at the primary threshold, both baselines give ≥ 5%; at the two sensitivity thresholds only the frozen one does.
