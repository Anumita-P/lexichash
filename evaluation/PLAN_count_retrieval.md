# Plan: recall at 5n and cost for existing rankings over the depth-14 candidate universe

**Status:** approved in principle (review of 16 Dec 2026). Committed before any number is computed; changes go in dated addenda.

This is a measurement only:
- no new retrieval algorithm, score change, learned model, threshold tuning or new feature;
- no LexicHash reruns;
- collision volume is a cost proxy, not a runtime.

## 1. Universe and truth
- **Universe**, per run (all Stage 2 runs, four cohorts): every key (read pair + orientation, as in Stage 2) whose two reads
  share ≥ 14 bases under at least one mask. It is taken from the stored sketches (`ovlib.key_offsets`).
- **Truth:** frozen A0. θ ≥ 0.2 is primary; ≥ 1,000 bp and > 0 bp are sensitivity checks. Unjudged pairs are excluded from
  precision and counted.
- **Units:**
  - the budget B is the 5n pool's line count, in keys;
  - recall is over distinct true pairs, with the Stage 2 denominator (all true pairs among uniquely placed reads);
  - the universe's own ceiling is reported.

## 2. Rankings (existing, fixed parameters)
Each key gets *y* on all masks, with Stage 2's strand rule (`scorer_ablation.y_matrix`, `rc_strand_aware`).

| Ranking | Definition | Role |
|---|---|---|
| MAXY | max *y* | LexicHash as it ranks now |
| `count_ge` t = 14 | masks with *y* ≥ 14, i.e. the matching-mask count | primary |
| `expdecay` | decay 0.1, top 100 (code default) | primary |
| `count_ge` t = 16, 18, 20, 22, 24 | the existing grid | reported, no t chosen |
| `expdecay` | decay 0.01, top 100 (leave-one-out choice, batch 14) | reported |

## 3. Quantities per run × ranking
- **Selection:** the top B keys, filled level by level in descending score.
- **Recall:** expected, best and worst pair recall over tie order at the boundary (Stage 2's `fill` and `recall_stats`).
- **Composition:** expected precision, i.e. the true share of the judged selected keys.
- **Boundary:** the B-th score and the number of keys tied at it.
- **Separation:** the AUC of each ranking's score between true and false keys:
  - in P1 (the 5n pool) and P2 (the 20n pool minus the 5n pool);
  - in the full universe.

  This is the selection-effect check.
- **Cost, in the universe:**
  - unique pairs and keys;
  - pair-mask incidences (distinct key × mask with *y* ≥ 14);
  - collision volume V(*d*) = Σ over masks Σ over nodes at depth *d* of C(size, 2), over all sketch rows, at *d* = 14 and at
    the run's 5n cutoff level. V(cutoff) is the volume that MAXY retrieval reaches.
- **Check:** MAXY's expected recall must reproduce Stage 2's original recall wherever Stage 2's 20n list is complete down to the
  cutoff.

## 4. Reading (default; you decide)
The review's outcome table, with one number fixed now:
- a gain over MAXY below **2 points** of expected recall in the median NCTC set counts as "barely improves", and that
  direction closes;
- otherwise the size of V(14) / V(cutoff), with *P. falciparum* read on its own, decides whether a cost-aware retrieval problem
  exists.

Cohorts are reported separately. No model is fitted, so no cross-validation is needed.

## 5. Outputs
- `evaluation/offset_validation/count_retrieval.py`;
- `evaluation/results/offset_validation/COUNT_RETRIEVAL.md`;
- `count_retrieval_{cohort}.csv`.
