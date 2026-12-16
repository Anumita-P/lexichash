# Decision note: edge-truth and retrieval cycle (16 Dec 2026)

Criteria fixed in `evaluation/PLAN_edge_truth_and_retrieval.md` (Amendment A4) before any result. Evidence: `STAGE1_EDGES.md`,
`STAGE2_RETRIEVAL.md`. Primary pair truth: θ ≥ 0.2.

| Criterion | Rule | Result | Status |
|---|---|---|---|
| **C1, budget** | False-pair keys ≥ 10% of the budget in the median NCTC set, and in *P. falciparum* | NCTC median **24.4%** (14.3–47.9%; every one of the 38 sets above 10%); *P. falciparum* **56.9%** | **Met** |
| **C2, recall** | Oracle gain ≥ 5% relative in ≥ 19 of 38 NCTC sets, in *P. falciparum*, and in ≥ 1 *E. coli* technology (median of 3 windows) | NCTC **34 / 38** (median +18.7%, +13.2 pp); *P. falciparum* **+42.4%** (+22.7 pp); *E. coli* HiFi +110% and Nanopore +43% (frozen rule), or +12.5% and +22.2% against the pool as written | **Met** |
| C3, signal (diagnostic) | False-pair flag rate ≥ 50% and true-pair rate < half of it | False-pair keys flagged 5.3% (NCTC), 31% (*P. falciparum*), 1–4% (*E. coli*); met in 0 of 249 runs | Not met |
| Graph drift | NCTC five-edge p90 > 500 bp on all-locus-correct paths in ≥ 19 of 38 sets | **0 / 38** (median 310 bp, max 484 bp; ≥ 314 judged paths per seed) | Not met |

**Robustness.**
- C1 and C2 hold at both sensitivity thresholds for NCTC (C2 37/38 and 36/38) and *P. falciparum*.
- They hold for NCTC and *P. falciparum* under either tie baseline (Addendum A5).
- The *E. coli* condition is the only part that depends on a choice. At the sensitivity thresholds it passes under the frozen rule
  but not against the pool as written (+2.4 to +4.3%), because at those thresholds few *E. coli* false pairs remain.
  At the primary threshold it passes both ways.

## Outcome: 1, repeat-aware candidate retrieval

*[Qualified: Addendum 1, 16 Dec 2026 (end of file) — the best-supported direction, not an established contribution.]*

C1 and C2 are met, so under the rules fixed beforehand the central contribution is **retrieval that keeps false pairs out of the
global budget**. The graph or uncertainty-propagation direction is closed: drift on correct edges stays within one cluster gap.

What the evidence establishes, and what it does not:
- **Established, per data set.** False pairs take a quarter of the NCTC budget and over half in *P. falciparum*. An oracle that
  removes them recovers most of the recall the budget misses: within about 1 pp of the 20*n* ceiling in NCTC, and 23 of 30 points
  in *P. falciparum*. They also join unrelated groups of reads.
- **An upper bound, not a method.** The oracle knows the reference. Any real method recovers at most this much.
- **The signal does not exist yet (C3).** LexicHash's own data (cluster counts, majority, padding) flags only 1–31% of false-pair
  keys, barely more often than true ones. A repeat-aware method needs **new evidence**, not a rule on existing fields. Whether
  such evidence is available at acceptable cost is the open question of the next phase, and it may fail.
- **Two kinds of false pair.** In NCTC, 14.6 of the 24.4 points are pairs whose reads do not overlap at all, consistent with
  repeat-induced matches; the rest overlap below θ = 0.2. In *E. coli* the false pairs are mostly short overlaps, so its gain says
  little about repeats.
- **Padding is not a retrieval problem:** at most +0.7 pp recall in any NCTC set.
- **For the benchmark:** about a quarter of the reference-true pairs that LexicHash retrieves on NCTC are opposite-strand pairs
  missing from the SJS truth. Any future AUPRC claim on NCTC is affected by this. It is recorded here and not acted on.

## Boundary

This diagnostic line stops here, as agreed. The next phase is algorithmic alternatives and literature novelty for repeat-aware
candidate retrieval under a global budget. No change to retrieval, scoring or thresholds has been made or is authorised by this
note.

## Addendum 1 (16 Dec 2026, after review)

- **Status of the outcome.** This cycle establishes that candidate-budget waste is a substantial problem. It does not establish
  that a practical repeat-aware retrieval method is feasible. Repeat-aware retrieval is the **best-supported research direction**
  from this cycle, not the established contribution; the task now is to find a credible way to close the gap between the oracle
  and the actual retrieval system.
- **C3 is the decisive negative result.** The existing key-level signals do not contain enough information, so the next phase
  does not combine them into heuristics. The question is whether sequence evidence that sketch construction discards or compresses
  can separate genuine shared neighbourhoods from repeat-induced matches.
- **Narrative qualifications to keep:**
  - a false pair is not necessarily repeat-induced; pairs that overlap below θ = 0.2 are not attributed to repeats;
  - the oracle is an upper bound with reference access, not an achievable method;
  - for *E. coli*, the comparison against the pool as written is the relevant one; the frozen-rule gain reflects tie order, and
    organism and platform are confounded, so it is not a controlled technology comparison.
- **Benchmark validity is a separate limitation.** The benchmark is not changed retrospectively; any revised evaluation reports
  both the original SJS-compatible metric and a strand-complete reference-based metric.
- **Requirements for any candidate method:**
  - new information beyond the existing signals;
  - efficiency under the global budget T = αn;
  - robustness to repeats (no budget spent on unrelated copies);
  - improved actual candidate recall, validated independently of the oracle.
- No experiments until the algorithmic literature has been reviewed and a genuinely new candidate identified.
