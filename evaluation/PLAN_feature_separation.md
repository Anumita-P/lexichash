# Plan: feature-separation analysis for node frequency (A) and matched extent (B)

**Status:** proposed 16 Dec 2026; approved after clarification with Amendments S1–S5 (end of file), committed before any number. It follows the decision in `literature/repeat_aware_retrieval_synthesis.md`,
Addendum 1.
- It is a diagnostic in the sense of C3. It tests no method and changes no retrieval, scoring or threshold.
- This file is committed **before any number is computed**. Changes after that go in dated addenda.

## 1. Data (stored, no reruns)
- **Runs:** the Stage 2 runs.
  - NCTC: 38 sets × 3 seeds.
  - Error-free simulations: 38 × 3.
  - *E. coli*: 6 sets × 3, HiFi and ONT.
  - *P. falciparum*: × 3.
- **Inputs:** stored sketches, pick positions, read lengths, the 5n pools and the 20n reruns.
- **Truth:** frozen as in `PLAN_edge_truth_and_retrieval.md` A0.
  - θ ≥ 0.2 is primary; ≥ 1,000 bp and > 0 bp are sensitivity checks.
  - Unjudged keys are excluded and counted.
- The features use only LexicHash's own data. The reference enters only through the truth labels and §4.3.

## 2. Populations (unit: key)
- **P1, the decision population:** judged keys in the 5n pool as written, as in C3. This is primary.
- **P2, the margin:** judged keys in the 20n pool but not the 5n pool, the keys that would enter if false keys left. Secondary.

## 3. Features
- **A, node frequency.** For each mask a key matches, the node size is the number of sketch rows (read strands) that share the
  key's matched prefix of length *y* under that mask.
  - `A_top`: the node size at the key's MAXY masks (the smallest, if tied).
  - `A_med`: the median over the key's matching masks of log node size.
- **B, matched extent.** Taken on the key's median-chosen offset cluster, as in Stage 2. From that cluster's offset and the two
  read lengths, take the implied overlap on the lower read.
  - `B_cov`: (span of the agreeing picks + *y*) / length of the implied overlap.
  - `B_end`: the larger of the two gaps between the outermost agreeing picks and the ends of the implied overlap, divided by the
    implied overlap length.
  - Undefined below 3 agreeing masks: that share is reported, not scored.

## 4. Questions
1. **Separation where retrieval decides (Q1).** Per run, the AUC of each feature between false and true keys:
   - within strata of MAXY level, the quantity retrieval ranks by, pooled with true × false weights;
   - for B, also within strata of the agreeing-mask count (3–4, 5–8, 9–16, > 16).

   At the retrieval level: the share of false keys beyond the true keys' 90th percentile in the same stratum, i.e. at a 10%
   loss of true keys.
2. **Beyond the existing fields (Q2).** The same within-stratum AUC, with the strata also split by the C3 flag (≥ 2 clusters,
   no majority, or padding only) and by matching-mask count (bins as for B).
   - Sensitivity: per run, 5-fold cross-validated logistic regression, existing fields alone vs existing fields plus the
     feature, ΔAUC.
3. **Persistence (Q3).** Values are reported per run and per set (mean of seeds), then summarised by cohort.
   - *E. coli* is reported by platform.
   - Per seed, as a stability check.

**Descriptive only:**
- AUCs split by kind of false key: non-overlapping (consistent with a repeat) vs overlapping below θ.
- For B, the distribution of `B_cov` for true keys by agreeing-mask count, in error-free simulations and on real data. This shows
  the shape that mask selection gives with no repeat, the end-effect question.
- **Copy number:** for NCTC non-overlapping false keys, the number of copies in the reference of the matched *y*-mer at the MAXY
  mask, and A's AUC for 2 copies vs ≥ 3. This tests the two-copy limitation directly.

## 5. Reading the results (fixed now, primary truth, P1)
A feature **carries usable new information** only if all three hold:
- **(i) Q2:** the median NCTC set AUC is ≥ 0.70, and the AUC is ≥ 0.60 in at least 30 of 38 sets;
- **(ii) same direction:** AUC > 0.5 on *P. falciparum* and on each *E. coli* platform;
- **(iii) retrieval level:** the median NCTC share of false keys beyond the true 90th percentile is ≥ 30%.

Outcomes:
- If (i)–(iii) hold, the feature is **worth algorithmic development**; you then decide.
- If Q1 passes the same bars but Q2 does not, it is **redundant with the existing fields**.
- Otherwise it is a **negative result for that direction**.
- Simulations are reported and do not gate.

The other two truth thresholds and P2 are reported beside the primary result. They do not change the reading.

## 6. Outputs and cost
- New: `evaluation/offset_validation/sep_features.py`; results in `evaluation/results/offset_validation/SEPARATION.md` and
  `separation_{nctc,sim,ecoli,malaria}.csv`.
- My estimate is under an hour of computing in the cloud workspace, where the stored outputs are, with no LexicHash reruns.
- Copy-number counting adds a pass over 38 references.

## Amendments S1–S5 (16 Dec 2026, after review, before any number)

Scope, populations, questions and the thresholds in §5 are unchanged.

**S1. Orientation.** Each feature is scored so that true keys are expected higher:
- the scores are −`A_top`, −`A_med`, +`B_cov` and −`B_end`;
- AUC = P(score of a true key > score of a false key) + ½ P(tie);
- above 0.5 always means separation in the expected direction, and values below 0.5 are reported as they are.

**S2. B's geometry.** This supersedes the §3 wording.
- **Coordinates:** the lower read (smaller index), forward strand, 0-based, half-open.
- **Cells:** one per (key, mask), as in Stage 2. A cell's block is [*s*, *s* + *y*) on the lower read, with reverse-strand
  picks converted as in Stage 2 (*L* − pos − *y*).
- **Agreeing cells:** the key's cells in its median-chosen cluster (Stage 2's rule). The offset is that cluster's median, in
  Stage 2's units of 2*b*.
- **Implied overlap *I*, clipped to both reads:**
  - same strand: *d* = ((*L*lo − *L*hi) − offset) / 2 and *I* = [max(0, *d*), min(*L*lo, *L*hi + *d*));
  - opposite strand: *D* = (offset + *L*lo + *L*hi − 2) / 2 and *I* = [max(0, *D* − *L*hi + 1), min(*L*lo, *D* + 1)).
- **Span:** each block is clipped to *I*, and a block wholly outside *I* is dropped (counted). The span runs from the earliest
  clipped block start to the latest clipped block end.
- **Values:** `B_cov` = span / |*I*|, and `B_end` = max(first start − start of *I*, end of *I* − last end) / |*I*|. If no
  block meets *I*, `B_cov` = 0 and `B_end` = 1.
- **Undefined:** below 3 agreeing cells, or when |*I*| ≤ 0. The numbers of undefined true and false keys are reported per
  matching-mask stratum and per agreeing-count stratum.

**S3. C3 strata.** The three flags are exactly Stage 2's and can overlap:
- ≥ 2 clusters of size ≥ 2;
- no majority, i.e. the largest cluster holds ≤ half the key's masks;
- padding only, i.e. a pool key with real-base MAXY below the cutoff.

Q2 uses their 8 mutually exclusive combinations.

**S4. Sparse strata.**
- **Estimable stratum:** an AUC is computed only in a stratum with ≥ 10 true and ≥ 10 false keys. Otherwise the stratum is
  "not estimable". Class counts are reported for every stratum.
- **Run:** a run's AUC pools its estimable strata with true × false weights. It is not estimable if those strata hold < 50% of
  its false keys.
- **Set:** a set's value is the mean over its estimable seeds. A set with none fails the 30-of-38 count and is left out of the
  median; the number is reported.
- No stratum is merged after results are seen.
- **Retrieval metric:** in each estimable Q1 stratum, *t* is the 10th percentile of the true keys' scores (NumPy, linear), and
  keys strictly below *t* are rejected. The result is the false keys rejected over all false keys in estimable strata, weighted by
  false keys. The realised loss of true keys is reported beside it, along with per-stratum values. This is a **diagnostic
  threshold, not a proposed retrieval rule**.

**S5. Cross-validation sensitivity.**
- **Read-disjoint folds:** each read is assigned at random (fixed seed) to one of 5 folds. Test keys have both reads in fold *f*;
  training keys have both reads outside it. Baseline and augmented models use the same folds and the same keys.
- **Existing fields:** MAXY, log₂ matching masks, number of clusters of size ≥ 2, largest-cluster share, no-majority flag,
  padding-only flag.
- **Added features:** A adds log `A_top` and `A_med`. B adds `B_cov` and `B_end`, on keys where B is defined.
- **Model:** features standardised on the training fold; L2 logistic regression, C = 1, lbfgs, 2,000 iterations.
- **Output:** ΔAUC on the pooled test predictions. A run is not estimable with < 10 test keys of either class.
- This is a sensitivity analysis and does not override the stratified AUC.

**Reporting.**
- The spread across sets (IQR) and across seeds (SD per set) is reported beside each criterion.
- The §5 thresholds are research decision thresholds, not significance tests.
- A and B are not combined in this analysis.
- **Copy number (§4, descriptive).** For non-overlapping false keys with MAXY ≥ 20, the matched *y*-mer is taken from the lower
  read at the cell behind `A_top`. Its exact occurrences in the reference are counted on both strands and classed as 0, 1, 2 or
  ≥ 3. Keys with MAXY < 20 are left out, because chance hits occur at that length, and their number is reported.

## Amendment S6 (16 Dec 2026, after the results; written before any S6 number)

A bounded analysis that explains the gap between the stratified Q2 (B median 0.73) and the model ΔAUC (+0.006). It is
descriptive and has no pass/fail rule. No retrieval change, no new feature, no A+B, no bin search, no tuning.

**Scope.**
- Population P1, θ ≥ 0.2, all four cohorts; NCTC is primary.
- Features are recomputed with `sep_features.py`'s functions. A run is used only if its key counts and its S5 baseline AUC
  reproduce the committed `separation_*.csv`.

**Models.** All use the S5 procedure unchanged:
- the same read-disjoint folds (seed 20261216 + run seed; grouping unit = read);
- training-fold standardisation;
- L2 logistic regression, C = 1.

The models, each on two key sets (all judged keys, and the keys where B is defined):
1. each of the six existing fields alone;
2. all six with one field left out (six models);
3. all six;
4. all six + `B_cov`;
5. all six + `B_end`.

Items 4 and 5 use only the B-defined key set.

**Reported per model:**
- the AUC of the pooled test predictions;
- the share of false keys whose predicted score lies below the true keys' 10th percentile, on the pooled test predictions. This
  addresses saturation: a gain at a retrieval-like operating point that global AUC can hide.

**Finer strata.** Fixed now, with S4's minimum of 10 keys per class:
- **Bins**, used for both the matching-mask count and the agreeing-mask count: each value 1–16 on its own, then 17–20, 21–24,
  25–32, 33–40, 41–48, 49–64, 65–80, 81–96, 97–128, 129–192, 193–256 and > 256.
- The Q2 stratified AUC of `B_cov` and `B_end` is recomputed with these bins in place of the coarse ones, with MAXY and the C3
  combination as before.
- The share of false keys in estimable strata is reported. A run below 50% is not estimable, as in S4.
