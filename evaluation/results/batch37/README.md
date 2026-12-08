# Batch 37: why substitutions shorten LexicHash matches more than indels (8 Dec 2026)

Plan and predictions, committed before any result: `evaluation/PLAN_batch37_matchlength.md` (commit c2a3def).
Code: `evaluation/matchlength_model.py`. Its sketch gives the same values as the C++ program on 3,000 of 3,000 checks
(random 1.5-2 kb sequences, cyclic masks, no reverse complements); its mutation step is error_model.py's, same draws (30 of 30 identical).
Main grid: 2,000 bp random sequences, 40 pairs per cell, 500 masks, e in {0.05, 0.10, 0.15, 0.20}, substitution share s in {0, 0.5, 1},
3 seeds. It reproduces E1's P(y >= 14) from the C++ program within 3 % in every cell (e.g. 15 %: 0.0898 / 0.0635 against E1's 0.0876 / 0.0645).

## Results

**The gap is real and grows with error.** P(y >= 14), indel-only over substitution-only: 1.10 (5 %), 1.23 (10 %), 1.41 (15 %), 1.41 (20 %).
At 10 kb (15 %, 2 seeds, 12 pairs each) the ratio is 1.48, so it does not shrink with read length.

**Split of the gap** (log ratio of P(y >= 14), mean over 3 seeds; `decomposition_per_seed.csv`):

| e | ratio | anchor agreement (pi) | prefix given a homologous anchor | non-homologous but shifted anchors |
|---|---|---|---|---|
| 0.05 | 1.10 | 86 % | -7 % | 21 % |
| 0.10 | 1.23 | 82 % | 0 % | 18 % |
| 0.15 | 1.41 | 70 % | 12 % | 18 % |
| 0.20 | 1.41 | 81 % | -7 % | 26 % |

Per seed the anchor share ranges from 62 % to 97 %; the prefix share is noise around zero.

**Mechanisms (15 % error, `probe_hit_survival.csv`, `bookkeeping_cells.csv`):**
1. *Window bookkeeping.* In an l-base window a substitution can hit any of l bases; an insertion after the last base does not break the
   window, so indel-only windows have about l - 1/2 sites. Measured clean windows (l = 14): 0.112 indel-only against 0.103 substitution-only.
   Prediction P1 (difference under 2 %) fails: 3 % at 5 % error, 6 % at 10 %, 8 % at 15 %, 10 % at 20 %.
2. *Survival after a hit.* The minimum is decided by its first ~6 bases (mean distinguishing depth 5.98), which are almost all the mask's
   preferred base (mean rank 0.13 against 1.5 at random). A substitution there always replaces a preferred base by a worse one: the anchor
   survives 5.0 % of hits. After an indel the base sliding into place is new and can be preferred: survival 9.2 % (deletion), 10.9 % (insertion).
3. *Displacement.* With no hit in the distinguishing prefix, the anchor is kept 62.3 % of the time with substitutions and 65.4-67.1 % with indels.
4. *Shifted anchors.* With indels, 0.8 % of non-homologous anchors still share >= 14 bases (substitutions: 0.0 %), adding 18-26 % of the gap.
   *Follow-up (8 Dec, `shifted_anchor_probe.csv`, e = 0.15, indels only, 2 seeds x 20 pairs, 119 cases):* 109 of 119 (92 %) are the same
   anchor under an equivalent alignment. In 63 the anchor start sits in a run of two equal bases and the indel is labelled one base to the
   other side (offset +-1); in 46 the copy's anchor starts on an inserted base that copies its neighbour. The error model's position map
   (`hmap`) decides which copy of a repeated base was edited, and that choice is arbitrary. So "shifted anchors" are mostly a labelling
   artefact of our homology definition: they belong with anchor agreement, not as a separate mechanism. The ratio itself is unaffected
   (y compares content).
   *Main grid recomputed (8 Dec, `main_grid_ambiguity_aware.csv`, `decomposition_ambiguity_aware.csv`):* `run_cell` now also returns
   `hom_amb` (function `equivalent_anchor`): an anchor also counts as homologous when both anchors begin with a run of the same base,
   the first base after the run in Y is the copy of the first base after the run in X, the run lengths differ by at most 2, and an
   insertion or deletion lies in X's run or up to 2 bases before it. It adds no random draws: the 24 indel-only and substitution-only
   cells reproduce the old P(y >= 14) and pi exactly, and no substitution-only anchor is reclassified. On the cell checked first it
   catches 107 of the 109 non-homologous anchors with y >= 14. Anchor agreement rises by 0.012-0.020 in indel-only cells. Split of the
   log ratio, mean over 3 seeds, old -> ambiguity-aware anchor share: 86 -> 106 % (5 %), 82 -> 102 % (10 %), 70 -> 87 % (15 %),
   81 -> 105 % (20 %). Per seed the anchor share is 78-124 %, the share of the match after a homologous anchor -24 to +22 % (noise
   around zero, as before), and the remainder ("shifted") 0.0-0.8 %. So, with placement ambiguity counted, anchor agreement carries
   the whole gap within seed noise.
5. *Continuation.* After the first indel inside a homologous prefix the match runs on for 0.46-0.68 bases on average (substitutions: ~0.01).

**Predictions** (decision rule: holds at e = 0.10, 0.15 and 0.20 in each of 3 seeds):

| | Prediction | Result |
|---|---|---|
| P1 | bookkeeping differs < 2 % | fails: 6-10 % (a real, definitional source of the gap) |
| P2 | anchor term >= 80 % of the gap | not supported: 62-97 % per seed (largest single term) |
| P3 | continuation ~1/3 base, <= 20 % of the gap | magnitude wrong (0.46-0.68 base); its share is within the 18-26 % "shifted" and noise terms |
| P4 | selected 32-mers hold longer runs | fails: longest run 3.2 in selected and random 32-mers alike |
| P5 | random-hash selection moves the ratio halfway to 1 | fails: 1.19 / 1.34 / 1.67 (well-mixed splitmix64 hash, 600 pairs per cell) against 1.23 / 1.41 / 1.41 |
| P6 | a source with no runs moves the ratio toward 1 | not supported: 1.16 / 1.18 / 1.39, lower at 10 and 15 % but not in every seed |

So the gap is **not** specific to the mask order: a minimum over substrings under any hash keeps most of it (P5). The parts that are
generic: window bookkeeping and displacement ("shifted anchors" are the same anchor; see 4). The part that is specific to LexicHash: substitutions in the preferred-base
prefix never keep the anchor, indels sometimes do.

**Model** (`model_vs_E1.csv`): P(y >= 14) = pi * c * (1 - e)^(14 - dbar) * (1 + shifted), with pi = E[(1 - e)^(d* - delta)] * exp(-lambda e)
+ (1 - E[(1 - e)^(d* - delta)]) * b, delta = 0 (substitutions) or 1/2 (indels), b and lambda and c fitted at e = 0.15 only, d* from the probe.
It predicts E1's C++ values at the other error rates within 2-4 % (8 % at 2 % substitution-only), and the indel/substitution ratio
1.27 / 1.38 / 1.51 against E1's 1.22 / 1.36 / 1.50 at 10 / 15 / 20 %. It overestimates the ratio at 2-5 % error. It is semi-empirical:
5 fitted numbers per type.

**Homopolymer-clustered indels** (s = 0.2, homopolymer share 0 against 0.8, `homopolymer_cells.csv`): P(y >= 14) 0.186 -> 0.248 (10 %),
0.079 -> 0.145 (15 %); anchor agreement 0.445 -> 0.516 and 0.312 -> 0.411. Clustering indels into runs makes LexicHash matches longer,
in line with E3's raw AUPRC rising with the homopolymer share (0.952, 0.960, 0.965 at q = 0, 0.5, 0.8).

## Limits
Random genomes without repeats; independent errors except in the homopolymer cells; 2 kb pairs (one 10 kb check); one model fitted on the
same simulator family it is checked against (E1 uses the C++ program but the same error model); no check against the original paper's Fig. 3
(their match lengths are not available); the link from this pair-level gap to E2's AUPRC is not modelled.
