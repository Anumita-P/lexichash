# Recall at 5n and cost for existing rankings over the depth-14 universe, 16 Dec 2026

Plan: `evaluation/PLAN_count_retrieval.md`, committed before any number (`34ffe1f`).

Code: `evaluation/offset_validation/count_retrieval.py`, with `summarise_count_retrieval.py`. Data:
`count_retrieval_{nctc,sim,ecoli,malaria}.csv`.

Checks, zero in all 249 runs:
- `count_ge` at t = 14 equals the matching-mask count;
- no universe key has MAXY < 14;
- every pool key is in the universe;
- MAXY over the universe reproduces Stage 2's original recall exactly (checked on a test run, all three thresholds).

Values are medians over sets (each set the mean of its seeds), at θ ≥ 0.2. Recall is expected over tie order at the boundary.
Collision volume V(*d*) is a cost proxy, not a runtime. It counts sketch-row pairs sharing *d* bases, summed over masks.

## Recall gain over MAXY at the same budget B = 5n keys

| Cohort | MAXY recall | `count_ge` t = 14 | `expdecay` 0.1 / 100 | `expdecay` 0.01 / 100 | V(14) / V(cutoff) | V(14) / B |
|---|---|---|---|---|---|---|
| NCTC (38 sets) | 0.782 | **+9.3 pp** [IQR 5.2–12.7] | +7.7 | +9.8 | **9.9** | 43 |
| *P. falciparum* | 0.540 | **+36.3 pp** | +36.3 | +36.1 | **108.5** | 152 |
| *E. coli* ONT | 0.527 | +20.5 | +16.9 | +19.4 | 6.9 | 103 |
| *E. coli* HiFi | 0.351 | +42.1 | +24.0 | +24.0 | 1.1 | 680 |
| Error-free simulations | 0.502 | +49.8 | +49.3 | +49.3 | 1.1 | 313 |

**Precision at 5n (NCTC):** MAXY 0.748; `count_ge` t = 14 0.847; `expdecay` 0.835 / 0.849.

**Higher t is worse.** On NCTC the gain falls from +9.3 pp at t = 14 to +0.4 pp at t = 24, and on *P. falciparum* from +36.3 to
+3.5. The universe's own recall ceiling is 0.991 or more in every cohort.

**Other truth thresholds, NCTC.** The gain of `count_ge` at t = 14 is +5.4 pp at ≥ 1,000 bp and +4.7 pp at > 0 bp.

**Selection effect (NCTC AUC, true vs false keys):**

| Ranking | P1 | P2 | Universe |
|---|---|---|---|
| `count_ge` t = 14 | 0.937 | 0.915 | 0.961 |
| MAXY | 0.630 | 0.854 | 0.954 |

The count stays informative outside the MAXY-selected pool. Unlike A, it does not reverse in P2.

## Reading under the plan's default (§4)

- **The direction does not close.** The NCTC median gain (+9.3 pp) is above the 2-point line.
- **The cost question is real.**
  - NCTC: about 10× the collision volume that MAXY's own retrieval reaches.
  - *P. falciparum*: about 108×, read on its own.

  This is the review's case "count-based rankings improve recall, but the depth-14 volume is large". A cost-aware retrieval
  problem may exist there.
- **HiFi and simulations are different.**
  - MAXY saturates at 32: the cutoff level is 32, and the keys tied there are 2–3 times B.
  - MAXY's recall is then mostly the tie order (best–worst gap of 79 pp on HiFi and 100 pp on simulations), and MAXY's own
    retrieval already reaches almost all of V(14).
  - So the large gains there are tie-breaking at no extra volume. They say nothing about cost.
  - The program's real tie order is not random on *E. coli* (Stage 2, A5), so the HiFi MAXY figure is expected-over-ties, not
    the pool as written.
- **Novelty is unchanged.** `count_ge` is MinHash-type evidence, and the best ranking on NCTC and *P. falciparum* is t = 14.
  Mash is the paper's baseline, so any count-based retrieval claim has to be read against it.
