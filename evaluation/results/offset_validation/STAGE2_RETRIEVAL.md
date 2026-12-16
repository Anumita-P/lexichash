# Stage 2: retrieval consequence of false pairs (16 Dec 2026)

Plan: `evaluation/PLAN_edge_truth_and_retrieval.md`, with Amendments A1–A4, the frozen pair truth (A0 resolved) and Addendum A5.
Code: `evaluation/offset_validation/stage2_retrieval.py`; inputs from `stage2_rank20.py` (20*n* reruns) and `stage2_keytables.py`.
Per-run rows for all three thresholds: `stage2_retrieval_{nctc,sim,ecoli,malaria}.csv`.

**Primary definition throughout:** a true pair has θ ≥ 0.2 (the `lh_eval.py` formula). The sensitivity thresholds a ≥ 1,000 bp
and o > 0 bp are reported separately at the end. Values are medians (range) over data sets of each set's mean over seeds.

**Checks.**
- All 249 20*n* reruns keep every pool key above the cutoff level unchanged and hold the cutoff level completely.
- Regenerated key tables match the committed step-1 values.
- Read lengths equal the FASTA lengths in every run.
- The oracle refill ran past the 20*n* list's complete levels in some runs. Where that happened with recall still below the
  20*n* ceiling (23 NCTC run-thresholds, 18 simulation run-thresholds), the refill's lowest level is only partly listed; these
  runs are flagged in the tables.

## Pool composition (NCTC, 38 sets)

- **Budget held by false pairs: 24.4% (14.3–47.9%).** The reads of 14.6% (4.8–45.9%) of the budget do not overlap at all; the
  remainder overlap below θ = 0.2.
- True pairs hold most of the rest, and unjudged pairs the remainder.
- Among true-pair keys, the median-chosen cluster is at the wrong location for almost none (NCTC1080 seed 1: 1 of 4,002).
- **The pool as written matches the expected value over tie order:** recall 0.782 against 0.782. The spread between best and
  worst tie order is 1.6 pp (max 17 pp).

## Recall: original, oracle, padding-only oracle, ceiling

| | NCTC (38) | *P. falciparum* (3 seeds, mean) | *E. coli* HiFi (3) | *E. coli* Nanopore (3) |
|---|---|---|---|---|
| False-pair share of budget | 24.4% (14.3–47.9%) | 56.9% | 12–16% | 18–20% |
| … of which reads do not overlap | 14.6% | 54.4% | 0.6–5.9% | 1.2–6.7% |
| Pair recall, as written | 0.782 (0.552–0.987) | 0.534 | 0.61–0.69 | 0.52–0.62 |
| Pair recall, original (expected) | 0.782 (0.553–0.985) | 0.540 | 0.32–0.41 | 0.44–0.53 |
| Pair recall, false-pair oracle (expected) | 0.983 (0.742–0.998) | 0.768 | 0.68–0.78 | 0.64–0.75 |
| Pair recall, whole 20*n* list | 0.995 (0.974–0.998) | 0.836 | 1.00 | 1.00 |
| **Oracle gain, relative (frozen C2)** | **+18.7% (+1.3 to +46.9%)** | **+42.4%** | +88 to +121% | +41 to +44% |
| Oracle gain, absolute | +13.2 pp (+1.3 to +30.8) | +22.7 pp | | |
| Oracle gain against the pool as written (A5) | +18.6% | +44.3% | +12 to +17% | +22 to +23% |
| Padding-only oracle, absolute gain | +0.11 pp (0 to +0.66) | +0.01 pp | | |

- **Removing false pairs and refilling recovers most of the recall the budget misses.** In NCTC the oracle comes within about 1
  pp of the 20*n* ceiling. In *P. falciparum* it recovers 23 of the 30 points between the pool and the ceiling.
- **Padding is negligible for recall.** Removing the padding-only keys changes pair recall by at most 0.7 pp in any NCTC set.
  The padding finding stays a correctness issue, not a retrieval one.
- ***E. coli*'s relative gains under the frozen rule are inflated** by its tie order (Addendum A5). Against the pool as written,
  the gains are +12 to +23%.

## Neighbourhood contamination (pool as written)

- False pairs join otherwise separate groups of reads: 789 bridging false pairs per NCTC set (254–2,299); 5,396 in *P. falciparum*.
- The largest connected component of the true-pair pool graph grows from 39 reads (23–106) to 781 (527–996) once false pairs are
  added. In *P. falciparum* it grows from 19 to 1,322.
- In *E. coli* the effect is smaller and more variable (13–354 bridging pairs).

## Does LexicHash already mark the false pairs? (C3, diagnostic)

Flagged = two or more offset clusters, no majority cluster, or padding-only.
- **False-pair keys flagged: 5.3% (0.8–23%) in NCTC, 31% in *P. falciparum*, 1–4% in *E. coli*.**
- True-pair keys flagged: 3.2%, 25% and 0.3–2.1%.
- C3 is met in **0** of 249 runs. The information LexicHash already computes does not separate false pairs from true ones.

## Benchmark truth on the same pools

- **NCTC:** of the reference-true pairs in the pool, 26.3% (15.7–35.3%) are absent from the SJS truth **and on opposite strands**;
  0.9% are absent on the same strand. Of the reference-false pairs in the pool, 2.0% are SJS-true.
- **This is the pool-level size of the missing opposite-strand labels.** About a quarter of the true pairs that LexicHash
  retrieves count as negatives in the benchmark.
- ***P. falciparum*** (paper truth): 7.2% of reference-true pool pairs are absent on opposite strands and 8.0% on the same strand.

## Sensitivity thresholds

| | θ ≥ 0.2 (primary) | a ≥ 1,000 bp | o > 0 bp |
|---|---|---|---|
| NCTC false-pair share (C1) | 24.4% | 15.4% | 14.6% |
| NCTC sets with oracle gain ≥ 5% (C2) | 34 / 38 (median +18.7%) | 37 / 38 (+11.3%) | 36 / 38 (+10.9%) |
| *P. falciparum*: false share / gain | 56.9% / +42.4% | 54.4% / +44.6% | 54.4% / +44.7% |
| *E. coli* HiFi median gain: frozen / against as written | +110% / +12.5% | +59% / +3.7% | +44% / +3.0% |
| *E. coli* Nanopore median gain: frozen / against as written | +43% / +22.2% | +10.5% / +4.3% | +6.3% / +2.4% |

The NCTC and *P. falciparum* conclusions hold at every threshold. The *E. coli* condition holds at every threshold under the frozen
rule, but against the pool as written only at the primary threshold.

## Error-free simulations (control, descriptive)

False pairs take 53% of the budget, and 35% are non-overlapping. But written recall is ≥ 0.95 in 61% of runs (median 0.992), so there is
little left to gain against the pool as written (median +0.8%). The frozen rule's gain (median +99%) reflects tie order,
because every key ties at MAXY 32, not retrieval (Addendum A5).

## All 38 NCTC sets (primary definition)

| Set | False-pair share of budget | of which non-overlapping | Recall: written / original (expected) / oracle / 20n ceiling | Oracle gain, relative / absolute (pp) | ≥ 5% |
|---|---|---|---|---|---|
| NCTC74 | 24.3% | 15.3% | 0.936 / 0.936 / 0.994 / 0.994 | +6.2% / +5.8 | yes |
| NCTC86 | 23.2% | 10.5% | 0.905 / 0.905 / 0.996 / 0.996 | +10.1% / +9.1 | yes |
| NCTC92 | 16.9% | 6.8% | 0.924 / 0.924 / 0.995 / 0.995 | +7.7% / +7.1 | yes |
| NCTC129 | 28.6% | 19.3% | 0.957 / 0.956 / 0.990 / 0.990 | +3.5% / +3.3 | no |
| NCTC204 | 29.7% | 18.0% | 0.987 / 0.985 / 0.998 / 0.998 | +1.3% / +1.3 | no |
| NCTC235 | 21.6% | 11.2% | 0.932 / 0.932 / 0.990 / 0.990 | +6.2% / +5.7 | yes |
| NCTC418 | 26.7% | 14.3% | 0.964 / 0.963 / 0.994 / 0.994 | +3.3% / +3.1 | no |
| NCTC1080 | 14.8% | 6.0% | 0.677 / 0.676 / 0.786 / 0.996 | +16.2% / +11.0 | yes |
| NCTC1936 | 37.5% | 32.7% | 0.775 / 0.774 / 0.992 / 0.992 | +28.2% / +21.8 | yes |
| NCTC2218 | 18.6% | 10.2% | 0.614 / 0.614 / 0.742 / 0.996 | +20.8% / +12.8 | yes |
| NCTC2366 | 15.0% | 4.8% | 0.731 / 0.731 / 0.836 / 0.997 | +14.4% / +10.5 | yes |
| NCTC2669 | 19.5% | 12.0% | 0.770 / 0.770 / 0.937 / 0.995 | +21.6% / +16.7 | yes |
| NCTC3046 | 20.3% | 7.1% | 0.925 / 0.925 / 0.994 / 0.994 | +7.5% / +6.9 | yes |
| NCTC3166 | 19.6% | 11.4% | 0.628 / 0.628 / 0.773 / 0.994 | +23.0% / +14.5 | yes |
| NCTC3168 | 20.5% | 10.5% | 0.686 / 0.686 / 0.838 / 0.996 | +22.1% / +15.1 | yes |
| NCTC3438 | 28.4% | 20.0% | 0.552 / 0.553 / 0.757 / 0.993 | +37.1% / +20.5 | yes |
| NCTC3750 | 21.4% | 13.0% | 0.809 / 0.809 / 0.973 / 0.996 | +20.3% / +16.4 | yes |
| NCTC3761 | 20.5% | 8.7% | 0.824 / 0.823 / 0.983 / 0.992 | +19.5% / +16.1 | yes |
| NCTC4001 | 26.1% | 18.1% | 0.651 / 0.651 / 0.845 / 0.998 | +29.9% / +19.4 | yes |
| NCTC4133 | 15.8% | 6.6% | 0.703 / 0.703 / 0.828 / 0.996 | +17.9% / +12.5 | yes |
| NCTC4136 | 18.7% | 8.8% | 0.790 / 0.790 / 0.926 / 0.995 | +17.3% / +13.6 | yes |
| NCTC4137 | 23.6% | 15.0% | 0.774 / 0.774 / 0.982 / 0.995 | +26.9% / +20.8 | yes |
| NCTC4163 | 24.5% | 14.0% | 0.761 / 0.762 / 0.974 / 0.998 | +27.9% / +21.3 | yes |
| NCTC4168 | 27.2% | 20.0% | 0.921 / 0.920 / 0.995 / 0.996 | +8.1% / +7.5 | yes |
| NCTC4169 | 30.6% | 23.6% | 0.879 / 0.878 / 0.997 / 0.997 | +13.5% / +11.9 | yes |
| NCTC4174 | 47.9% | 45.9% | 0.659 / 0.658 / 0.966 / 0.987 | +46.9% / +30.8 | yes |
| NCTC4199 | 25.1% | 18.0% | 0.873 / 0.872 / 0.989 / 0.990 | +13.4% / +11.7 | yes |
| NCTC4444 | 30.0% | 22.5% | 0.923 / 0.922 / 0.974 / 0.974 | +5.7% / +5.2 | yes |
| NCTC4669 | 27.9% | 20.0% | 0.729 / 0.730 / 0.939 / 0.990 | +28.7% / +20.9 | yes |
| NCTC4671 | 27.5% | 19.8% | 0.592 / 0.571 / 0.806 / 0.996 | +41.0% / +23.4 | yes |
| NCTC4673 | 14.3% | 5.1% | 0.738 / 0.738 / 0.852 / 0.998 | +15.5% / +11.4 | yes |
| NCTC4675 | 19.1% | 9.1% | 0.693 / 0.693 / 0.848 / 0.998 | +22.4% / +15.5 | yes |
| NCTC4725 | 16.9% | 5.4% | 0.879 / 0.879 / 0.996 / 0.997 | +13.3% / +11.7 | yes |
| NCTC4840 | 28.5% | 19.3% | 0.950 / 0.949 / 0.988 / 0.988 | +4.1% / +3.8 | no |
| NCTC5046 | 41.1% | 36.5% | 0.805 / 0.806 / 0.988 / 0.988 | +22.7% / +18.3 | yes |
| NCTC5047 | 44.7% | 38.1% | 0.820 / 0.821 / 0.990 / 0.990 | +20.6% / +16.9 | yes |
| NCTC5050 | 44.9% | 41.2% | 0.695 / 0.694 / 0.985 / 0.985 | +41.9% / +29.1 | yes |
| NCTC5051 | 35.6% | 30.3% | 0.731 / 0.731 / 0.990 / 0.996 | +35.6% / +26.0 | yes |
