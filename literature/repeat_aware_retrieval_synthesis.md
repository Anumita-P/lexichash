# Synthesis: what LexicHash discards, what others recover, what remains (16 Dec 2026)

Sources:
- the plan, `PLAN_reading_repeat_aware_retrieval.md`, approved with R1–R5;
- the evidence, `repeat_aware_retrieval_log.md`: §1–7 are Tier 1, §8 is Shasta, §9 covers LexicHash's forward citations.

Tags: **Derived** is our argument, given in the log; **Ours** is interpretation, not tested. No designs and no experiments here.
The four requirements are context for the comparison, not scores (R4).

## 1. Kinds of evidence

### Positional order
- **Papers:** OMH ([Marçais et al. 2019](https://doi.org/10.1093/bioinformatics/btz354)).
- **Cost:** ℓ-tuple sketch.
- **Repeats (req. 3):** Derived: no help. Order inside a shared copy is the same as in an overlap.
- **Carried by masks / prefix tree / MAXY?** Already implied by offset agreement.

### Span, or window co-occurrence
- **Papers:** strobemers ([Sahlin 2021](https://doi.org/10.1101/gr.275648.121)); mapquik
  ([Ekim et al. 2023](https://doi.org/10.1101/gr.277679.123)); Shasta's 4-marker features.
- **Cost:** linked seeds.
- **Repeats (req. 3):** only against repeats shorter than the span. mapquik fails below 93% identity (Derived for CLR: ≈ 0.04
  intact 31-mers per read).
- **Carried by masks / prefix tree / MAXY?** No for a single mask, which covers at most 32 bp. Span beyond that comes from offset
  clusters across masks.

### Diagonal or offset consistency
- **Papers:** DALIGNER ([Myers 2014](https://doi.org/10.1007/978-3-662-44753-6_5)); MECAT
  ([Xiao et al. 2017](https://doi.org/10.1038/nmeth.4432)); BELLA's binning
  ([Guidi et al. 2021](https://doi.org/10.1137/1.9781611976830.12)).
- **Cost:** per-pair counting.
- **Repeats (req. 3):** separates chance matches, not shared repeats (Derived). C3 found that LexicHash's offset fields do not
  separate them either.
- **Carried by masks / prefix tree / MAXY?** Yes, already: offset clusters.

### How often the matched value occurs
- **Papers:**
  - SJS weights ([Baharav et al. 2020](https://doi.org/10.1016/j.patter.2020.100081)), applied after all pairs are compared;
  - BELLA's reliable range, DALIGNER's cutoff and minimap2's (filters before matching);
  - Shasta's `maxBucketSize` ([Shafin et al. 2020](https://doi.org/10.1038/s41587-020-0503-6)), a hard cap during retrieval
    with no evaluation.
- **Cost:** O(1) per tree node.
- **Repeats (req. 3):** Derived: it separates high-copy repeats. A two-copy repeat only doubles the count, which is within the
  spread of coverage; BELLA assumes reads longer than repeats.
- **Carried by masks / prefix tree / MAXY?** Yes. The prefix-tree node size at the matched depth is already present during
  collection, **before the budget is spent**. It was not among the C3 signals.

### How far the agreeing matches extend
- **Papers:** the overhang rule of miniasm ([Li 2016](https://doi.org/10.1093/bioinformatics/btw152)), applied after
  mapping. DALIGNER leaves this test to later stages. MHAP estimates the ends but does not compare them with the overlap.
- **Cost:** O(number of matching masks) per key.
- **Repeats (req. 3):** Derived: it separates a repeat shorter than the overlap implied by the offset, whatever its copy number.
- **Carried by masks / prefix tree / MAXY?** Yes, from per-mask positions, the offset and read lengths. **Not used, not in
  C3.**

### How the budget is shared out (an allocation, not a signal)
- **Papers:** MECAT (top 100 per read); Shasta (kNN of 6); minimap2's chain cap.
- **Cost:** per-read heap.
- **Repeats (req. 3):** moves budget away from reads full of repeats, but cannot tell which of a read's pairs are false.
- **Carried by masks / prefix tree / MAXY?** It would replace the global top-αn.

LexicMap ([Shen et al. 2025](https://doi.org/10.1038/s41587-025-02812-8)) and multi-context seeds
([Tolstoganov et al. 2024](https://doi.org/10.1101/2024.10.29.620855)) add no row:
- LexicMap is reference alignment, with DUST filtering, and it wants all copies;
- multi-context seeds use a fixed frequency mask.

## 2. The account (R5)

**What LexicHash loses.** Each mask keeps one pick per read and passes on only "these reads share a prefix of length *y*". It
throws away:
- **(a) how many reads share that prefix**, which the tree counts but scoring ignores;
- **(b) where the agreeing picks sit relative to the overlap that their offset implies.**

Order and span add nothing beyond what offsets already carry. *[Narrowed: Addendum 1, item 2.]* C3 showed that the offset fields themselves cannot separate false
pairs.

**What existing methods recover.**
- (a) is fully covered as an idea, as a filter (DALIGNER, BELLA), a weight (SJS) and a retrieval-time cap (Shasta). None of
  them uses it under a global budget, and none of them evaluates what a cap throws away.
- (b) is covered after alignment (overhang rules). No sketch-level method found applies it before the candidate budget is spent.

**Derived: one limit that no read-pair evidence passes.** Two reads lying wholly inside copies of one long repeat:
- look like an overlap in content, order, span and extent;
- can be told apart only by copy number (a), and only when the copy number is high;
- otherwise need graph context, which is out of scope.

So (a) and (b) complement each other: (a) for high-copy repeats of any length, (b) for low-copy repeats shorter than the reads. *[Status: Addendum 1, item 3.]*
How NCTC's false pairs split between these cases is **not measured**; copy number was not recorded per repeat.

**Whether anything genuinely new remains.** Nothing in the reading is new as it stands. Both open quantities are known ideas
adapted to LexicHash (R3). Each would become a contribution only through a step that no paper read provides.

## 3. Candidate directions (at most three; two are offered)

**A. Collection that takes match frequency into account.** Uses node size at the matched depth.
- **R3 class:** engineering adaptation of SJS, BELLA and Shasta.
- **Novelty boundary:** new only if a rule is derived from T = αn and comes with a stated guarantee on the true pairs it keeps.
  Shasta's fixed cap of 10 has neither.
- **Weakness (Derived):** blind to two-copy repeats.

**B. Whether the matched extent agrees with the implied overlap.** Do agreeing picks spread across the implied overlap and reach
the read ends?
- **R3 class:** engineering adaptation of the overhang rule to sparse evidence.
- **Novelty boundary:** new only if a usable test has to account for where LexicHash's selection places picks. That depends on
  the open end-effect hypothesis in the assumptions log; if picks fall roughly uniformly, it is plain transfer.
- **Cost against requirement 2:** it needs a key's matches across masks, so it acts at or after pooling. That means collecting
  beyond αn.

**Not offered:**
- per-read allocation (direct transfer of MECAT or Shasta);
- span or order (shown above to add nothing for long repeats);
- A and B combined (a combination with no new idea stated).

**Is either credible?** Neither is credible as a genuinely new contribution until one fact is known: whether (a) or (b)
separates false-pair keys from true ones at all. The same kind of C3 test answered that question for the existing fields.

Choosing between A, B and "none" is your decision. So is whether that separation test runs: it needs the stored Stage 2
tables and is not authorized by the reading approval.

## Addendum 1 (16 Dec 2026, after review)

The text above is the literature-phase conclusion and is kept as written; this addendum records the decision and two
qualifications.

1. **Decision.**
   - A is not selected as the contribution: its novelty and its power to separate are unestablished.
   - B is not selected: its power to separate and its collection cost are unestablished.
   - A+B is not selected: no combined algorithmic idea is established.
   - **Neither** is the current position.
   - Next action: a **feature-separation analysis** of A and B on the stored Stage 2 evidence, the same kind of test as C3. It is
     not an experiment demonstrating a method. Algorithm design is deferred until its results are reviewed.
2. **Order and span, narrowed.** The claim is that, in LexicHash's representation and for the long-repeat ambiguity described,
   order and span give no independent way to tell copies of one repeat apart. It is not a general claim about what order or span
   carry in other sketches or situations.
3. **"Complementary" is an explanation, not a measurement.** That A covers high-copy repeats and B low-copy short ones is
   Derived. How NCTC's false pairs split between those cases has not been measured. Any paper keeps this distinction.
