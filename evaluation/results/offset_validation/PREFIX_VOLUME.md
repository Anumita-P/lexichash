# Depth-14 collision volume avoided by rare-first prefix filtering, 17 Dec 2026

Plan: `evaluation/PLAN_prefix_filter_volume.md`, committed before any number (`121cf27`).

Code: `evaluation/offset_validation/prefix_volume.py`. Data: `prefix_volume_{nctc,sim,ecoli,malaria}.csv`.

**What was measured.** This is a measurement only: no join was implemented, and volume is a cost proxy, not runtime.
- Strand-doubled records of 1,000 tokens, ordered rarest first.
- Threshold τ = the run's B-th strand-OR score; each record's prefix holds 1,000 − τ + 1 tokens.
- A collision counts as enumerated only if its token lies in **both** prefixes.
- The threshold is fixed at the final value, so these savings are an **upper bound** for prefix filtering alone. Positional and
  suffix filters are not modelled.

**Checks, in all 249 runs:**
- every universe key with strand-OR score ≥ τ remains a candidate (0 missing; the superset guarantee holds);
- the enumerated pair count equals the enumerated volume;
- V′(14) agrees with `COUNT_RETRIEVAL.md`'s V(14) once same-read pairs are removed.

## Results

Each value is the median over sets (a set is the mean of its seeds). Brackets are the IQR.

| Cohort | τ | Volume avoided | Volume left / MAXY's volume | (unfiltered V′(14) / MAXY's) | Candidates / universe keys |
|---|---|---|---|---|---|
| **NCTC (38 sets)** | 6.8 [4.0–15.3] | **14.0%** [7.1–20.3], max 27.7% | **8.5×** [4.8–12.6] | 9.9× | 0.83 |
| ***P. falciparum*** | 3.7 | **24.6%** | **85.3×** | 113.6× | 0.78 |
| *E. coli* ONT | 40.3 | 33.2% | 4.6× | 6.9× | 0.62 |
| *E. coli* HiFi | 248.7 | 50.3% | 0.53× | 1.07× | 0.18 |
| Error-free simulations | 49.0 | 22.2% | 0.84× | 1.07× | 0.27 |

## Reading (descriptive; the plan has no pass/fail rule)

- **NCTC.** Even as an upper bound, rare-first prefix filtering removes a median 14% of the depth-14 volume. It leaves 8.5× the
  volume that MAXY's retrieval reaches, against 9.9× without it.
- ***P. falciparum*.** It removes about a quarter, leaving 85×. Skipping each record's most frequent buckets does **not**
  remove the bulk of the volume. The volume is spread over buckets that stay inside at least one record's prefix.
- **What it means for exact filtering.** On the cohorts where count-based ranking gave its large recall gains at large cost
  (NCTC +9.3 pp, *P. falciparum* +36.3 pp), prefix filtering leaves most of the 10–100× gap in place. At these thresholds it is
  not a realistic route to closing it.
- **Where it does more.** Pruning is larger where τ is large (ONT, HiFi, simulations), but there MAXY's own volume is already
  close to V(14), so little cost was at stake.
- **What it does not test.** Positional and suffix filters, the dynamic threshold's extra work before it reaches *s_B*, and
  other exact methods. As the amended reading log states, this does not show that no exact method can do better.
