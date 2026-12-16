# Feature separation: node frequency (A) and matched extent (B), 16 Dec 2026

Plan: `evaluation/PLAN_feature_separation.md` with Amendments S1–S5. Its rules were committed before any number (`5775147`).

Code:
- `evaluation/offset_validation/sep_features.py` computes the features;
- `summarise_separation.py` applies §5.

Data: `separation_{nctc,sim,ecoli,malaria}.csv`, one row per run × population × truth threshold. Per-stratum counts are in
`separation/strata_*.csv.gz`.

Checks, zero in every cohort:
- MAXY agrees with the pool;
- the number of clusters agrees with the Stage 2 key tables;
- no pool key is missing;
- judged-key counts equal Stage 2's.

The §5 thresholds are research decision thresholds, not significance tests.

## Result under the fixed rules (P1, θ ≥ 0.2)

AUC is oriented so that > 0.5 means separation in the expected direction (S1).
- "Sets ≥ 0.60": a set that is not estimable counts as failing (S4).
- "Rejection": the share of B-defined (for A, all) false keys rejected at the true keys' 10th percentile.

| Feature | Q | NCTC median AUC [IQR] | Sets ≥ 0.60 of 38 (estimable) | Pf | *E. coli* HiFi | *E. coli* ONT | Rejection | Verdict |
|---|---|---|---|---|---|---|---|---|
| A_top | Q2 | 0.554 [0.526–0.583] | 3 (26) | n.e. | 0.802 | 0.614 | 0.198 | negative |
| A_med | Q2 | 0.607 [0.555–0.649] | 14 (26) | n.e. | 0.640 | 0.579 | 0.359 | negative |
| B_cov | Q2 | 0.736 [0.694–0.779] | 31 (34) | 0.732 | 0.744 | 0.778 | 0.396 | **worth algorithmic development** |
| B_end | Q2 | 0.729 [0.688–0.775] | 31 (34) | 0.697 | 0.753 | 0.767 | 0.356 | **worth algorithmic development** |

- **Q1 alone:** A_top 0.618, A_med 0.666, B_cov 0.736, B_end 0.733.
- **Variation between seeds:** the median SD per set across seeds is ≤ 0.021 for every feature.
- ***E. coli*:** each platform value is the mean of its three sets.

**What qualifies the B verdict.** These facts are measured; none of them changes the rule's result.
1. **B covers only part of the false keys.** It is undefined below 3 agreeing masks.
   - That is 24.1% of NCTC false keys (35,495 of 147,095) but 0.6% of true keys (2,341 of 394,803).
   - Measured against **all** false keys, B rejects 23.0% (B_cov) in the median set.
   - A_med rejects 35.9% of all false keys in the median set, at a realised true-key loss of 4.9% (B's is 10.2%). The tie
     structure of integer node sizes keeps A's loss below 10%, so this comparison is not like for like.
2. **The model-based check of Q2 is much smaller.**
   - The six existing fields alone give a cross-validated AUC of 0.943 (NCTC median).
   - Adding B raises it by a median **0.006**, and adding A by 0.003.
   - The stratified Q2, which the rule uses, and the model disagree in magnitude. The likely reason is that the matching-mask bins
     are coarse and B rises with the number of matches. This was not tested. Nor was it determined which existing field carries
     the 0.943.
3. **Mask selection is real.** In error-free simulations, true keys with 3–16 agreeing masks have a median coverage of only
   0.02–0.18; with more than 16 it is 1.00. Low coverage alone therefore does not mean a repeat. B separates only after
   stratifying by agreeing count, as done here. The cause of the concentrated picks was not examined.
4. **Where B is strong:**
   - against non-overlapping false keys, Q1 0.938, but estimable in only 23 sets;
   - against overlaps below θ, it is weaker, 0.633.
5. **Collection cost.** B was computed from all of a key's cells. Nothing here addresses the budget requirement.

## Reported beside the primary result (they do not change the reading)

**Q2 median NCTC AUC by truth threshold and population:**

| | A_top | A_med | B_cov | B_end |
|---|---|---|---|---|
| ≥ 1,000 bp | 0.631 | 0.779 | 0.935 | 0.926 |
| > 0 bp | 0.618 | 0.765 | 0.946 | 0.932 |
| P2, θ ≥ 0.2 | 0.452 | 0.441 | 0.716 | 0.692 |

In the margin (P2), A points the **opposite** way.

**Error-free simulations, Q2:**

| A_top | A_med | B_cov | B_end |
|---|---|---|---|
| 0.845 | 0.746 | 0.849 | 0.854 |

**A by kind of false key (NCTC, Q1):**
- non-overlapping: A_top 0.687, A_med 0.799;
- overlapping below θ: A_top 0.535, A_med 0.521.

**Copy number.** Applies to NCTC non-overlapping false keys, 97,704 in all.
- Not counted: 10,496 with MAXY < 20 and 2,226 with a non-ACGT *y*-mer.
- The matched *y*-mer occurs in the reference:
  - 0 times: 17,865 (cause not examined);
  - once: 5,558;
  - twice: 3,513;
  - ≥ 3 times: 58,046.
- A_top's Q1 AUC is 0.662 against two-copy keys (17 estimable sets) and 0.778 against ≥ 3-copy keys. This is consistent with the
  two-copy limitation.
- The count is of the 20–32-mer, not of the whole repeat.

## Addendum 1 (16 Dec 2026, decision after review)

- **A is closed** as a candidate direction. Its negative result and the copy-number analysis are kept as explanatory findings.
- **B continues** as the leading direction, as a constrained feasibility investigation. It is not yet algorithm development or a
  claimed contribution. No B-based retrieval is designed or implemented yet.
- **To carry forward:** the fixed diagnostic rule says B is worth algorithmic development, but the measured evidence does not yet
  show that B is worth the computational cost of using it in retrieval. In particular:
  - B rejects 23.0% of **all** NCTC false keys (median set). The 39.6% figure is over B-defined false keys only.
  - ΔAUC over the full existing model is +0.006.
  - B is weak against overlaps below θ.
  - Its cost under T = 5n is not established.
- **Next:** one bounded analysis of where the 0.943 baseline comes from (plan Amendment S6). After it, the question is whether B
  has enough independent value to justify studying its collection cost.
