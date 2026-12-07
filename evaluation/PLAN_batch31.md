# Batch 31 plan: experiments motivated by the seed papers

Written and committed before any result of this batch was looked at, so the predictions and decision rules below
cannot be adjusted afterwards. Papers read: Sahlin 2021 (strobemers), Maier & Sahlin 2023 (entropy), Karami et al. 2024
(randstrobe design), Sahlin 2022 (strobealign), Li et al. 2023 and 2025 (SubseqHash, SubseqHash2), Kille et al. 2023 (minmers),
Li 2018 (minimap2, homopolymer-compressed k-mers), Blassel et al. 2022 (mapping-friendly reductions), Rautiainen & Marschall
(MBG), Baharav et al. 2020 (spectral Jaccard), Greenberg et al. 2023 (LexicHash). Reading notes: the "Seed Papers for LexicHash" page.

## 0. A reasoning step that changes the plan

LexicHash scores a pair, per mask, with y = the length of the shared prefix of the two sketches, each the lexicographically
first substring under that mask. So y >= L needs (a) both reads to select the homologous position and (b) the first L bases after it
to be error free. An insertion, a deletion and a substitution all end the shared prefix at the edit. Under independent errors at
rate e this gives P(y >= L) = (1 - e)^L times the probability that the selection is stable, whatever the error type.

Two consequences.

1. LexicHash should be **indel-agnostic**: at the same total error rate, indel-only and substitution-only pairs should look alike.
   (Strobemers help k-mers because a k-mer match is clustered; our 500 masks already choose positions independently.)
2. A two-strobe sketch (16 + 16 bases, link by hash) needs the same number of error-free bases for the same y, plus a stable
   window for strobe 2. Under independent errors it cannot beat a contiguous 32-mer per mask. It could help only when errors
   are not independent (homopolymer runs, bursts). So I expect the randstrobe branch to stay closed, and the experiments
   below are built to test that expectation, not to assume it.

## 1. Experiments

| # | Question | Data | Runs where |
|---|---|---|---|
| E1 | Does the match length depend on the error type or only on the total rate? | random sequence pairs, 2,000 bp, total error 2-20 %, substitution share 0/25/50/100 %, 1,000 pairs per cell, 3 mask seeds | sandbox |
| E2 | Same question at read level, with partial overlaps and exact truth | random genome (sandbox) and real genomes (Aqua), reads of mean 9 kb, same grid | sandbox (reduced), Aqua (full) |
| E3 | Does homopolymer reduction help, and does the gain follow the homopolymer share of the indels? | NCTC (41 CLR sets), simulated reads with homopolymer share q of indels = 0, 0.5, 0.8; *P. falciparum* sim, real HiFi and ONT | sandbox (subset), Aqua (all) |
| E4 | Does an edit-tolerant match length (continue after the first mismatch or one indel) beat the exact prefix? | NCTC subset, error-grid reads | sandbox, Aqua |
| E5 | Does a hash-linked two-strobe sketch help? | only if the gate below opens | not run unless gate opens |

Reductions in E3: `raw`; `hpc` (every run collapsed to one base); `cap2` (runs longer than 2 cut to 2). Reads keep their order and
ids; the truth keeps its original read lengths (theta uses the original lengths), which needs `--truth-fasta` in `scorer_ablation.py`.

Scorers everywhere: max y (original), exp-decay 0.1 top 100 (default), mean of top 100, exp-decay 0.02 all masks
(candidate, pending held-out confirmation), count y >= 14. Pools: `all_pairs` and `pipeline_a5`.

Metrics: AUPRC (primary), AUROC, **precision at 80 % recall** (the LexicHash paper's comparison number, via MHAP),
**recall at 90 % precision**, and for E1 the probability that a mask reaches y >= 14 and the true-positive rate at a
false-positive rate of 1e-4 against 200,000 unrelated pairs.

Seeds: 3 mask seeds (1, 2, 3) wherever time allows; results are always paired by seed.

## 2. Predictions and decision rules (fixed now)

* **H1 error-type invariance (E1, E2).** At equal total error e in {5, 10, 15 %}, indel-only and substitution-only agree within 0.03
  absolute in TPR at FPR 1e-4 (default scorer) and within 0.02 AUPRC at read level. **Gate:** if indel-only is lower by at least 0.05 (E1)
  at two of the three rates and by at least 0.03 AUPRC (E2) at two of three, the randstrobe branch (E5) opens. Otherwise it stays closed
  and I report the invariance as a finding.
* **H2 homopolymer share (E3).** Gain of `hpc` over `raw` in AUPRC (default scorer, all_pairs) is at most 0 at q = 0, and positive at
  q = 0.8. On NCTC the mean gain is positive; on *P. falciparum* and on ONT it is zero or negative; on HiFi it is about zero (saturation).
  H2 is rejected if the gain at q = 0.8 is not above the gain at q = 0 by at least 0.01 in 2 of 3 simulation seeds.
* **H3 edit-tolerant match (E4).** Tolerant y raises AUPRC of the default scorer by at least 0.005 at total error 15 % in the
  error grid; the gain on NCTC is smaller. Rejected if the gain is below 0.005 at 15 %.
* **Not run in this batch:** the entropy-versus-AUPRC study (the entropy model is defined on sampling-position patterns, not on seed
  content), minimizer subsampling, hybrid/alt/multistrobes (no matching weakness in LexicHash), SubseqHash as an outside baseline
  (needs its code and a decision on parameters).

## 3. Limits of the design (stated in advance)

* The sandbox genome is random (no repeats, 50 % GC). Repeats and GC structure are what hurt on real genomes, so the Aqua runs on real
  genomes are the ones to quote; the sandbox grid tests mechanisms.
* The mutation model draws each base independently at rate e. Real CLR/ONT errors also depend on the local sequence; q (homopolymer
  share) is the only dependence modelled.
* Truth from reference coordinates (simulations) or DALIGNER (NCTC); a minimap2 re-score of NCTC is attempted only if minimap2 can be installed.
* The exp-decay 0.02 / all-masks scorer was chosen after seeing batch 29 data; this batch does not confirm it (that is the held-out run).
