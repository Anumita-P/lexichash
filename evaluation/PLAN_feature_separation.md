# Plan: feature-separation analysis for node frequency (A) and matched extent (B)

**Status:** proposed 16 Dec 2026, not approved. It follows the decision in `literature/repeat_aware_retrieval_synthesis.md`,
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
