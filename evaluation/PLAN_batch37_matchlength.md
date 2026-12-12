# Batch 37 plan: why substitutions shorten LexicHash matches more than indels (written before any result, 8 Dec 2026)

Observation to explain (batch 31, E1, 2,000 bp random sequences, 500 masks, 15 % total error): share of masks with y >= 14 is
0.088 with indels only and 0.064 with substitutions only, while the decay of P(y >= l) over l gives the same effective error
(0.146 and 0.150). So the difference sits in the intercept of P(y >= l), not in its slope.
Reading notes and the four candidate mechanisms: Claude Doc "Reading notes: papers for the match-length model".

## Steps
1. Bookkeeping: in the simulator (evaluation/error_model.py), measure for each error type the realised share of read windows of
   length l that are an unedited copy of the source (no substitution, insertion or deletion inside, contiguous homology).
2. Instrumented simulation (evaluation/matchlength_model.py): a re-implementation of the sketch, checked to give the same sketch
   values as the C++ program on the same sequences and masks, plus a homology map from the mutation step. Per mask: homologous
   anchors or not, y, cause of a lost anchor (the source minimum's distinguishing prefix hit by an event, or displaced by a new
   smaller string elsewhere), the first event inside a homologous prefix and the extra length after it, homopolymer content of
   the selected 32-mers. Grid: e in {0.05, 0.10, 0.15, 0.20}, substitution share in {0, 0.5, 1}, 2,000 bp, 500 masks.
3. Ablations: (a) selection by a random hash of the 32-mer instead of the mask order, prefix scoring unchanged; (b) source
   sequences with no two equal neighbouring bases.
4. Model: P(y >= l) ~ pi(e, type) * (1 - e)^l (+ continuation term), pi from step 2's loss rates; checked against E1 curves, E2 AUPRC.
5. Homopolymer-clustered indels: existing E3 results (raw reads, q = 0, 0.5, 0.8) read for the effect of clustering on raw AUPRC.

## Predictions (fixed now)
- P1 (bookkeeping): the realised clean-window rate differs by less than 2 % (relative) between types at each e. If it differs
  by more, the gap is (at least partly) an artefact of the simulator, and this is reported first.
- P2 (anchor): the share of masks with homologous anchors (pi) is lower for substitutions than for indels at every e >= 0.10, and
  the ratio pi(indel) / pi(sub) accounts for at least 80 % of the ratio of P(y >= 14) at e = 0.15.
- P3 (continuation): after the first indel inside a homologous prefix the match continues for about 1/3 base on average on random
  sequence (chance agreement 1/4 per base); it accounts for at most 20 % of the gap.
- P4 (anchors in runs): selected 32-mers hold longer homopolymer runs than random 32-mers of the same sequence.
- P5 (random-hash selection): the indel/substitution ratio of P(y >= 14) moves at least halfway toward 1.
- P6 (no runs): the ratio moves toward 1.
Decision rule: a mechanism is called "supported" only if its prediction holds at e = 0.10, 0.15 and 0.20 in each of 3 seeds.
