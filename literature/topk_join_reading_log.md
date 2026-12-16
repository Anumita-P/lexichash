# Reading log: top-k set-similarity join and threshold aggregation (17 Dec 2026)

This is literature-review work. It commits to no algorithm and no experiment. The scope was set in the review of 17 Dec:
- Xiao et al. read in full;
- Fagin et al. read only for the assumptions behind its exact top-k guarantees;
- a synthesis, with no proposal.

**Tags**
- **[account]**: a fetch tool's summary of the paper's full text, not the text itself.
- **Derived**: our argument.

**Our numbers** come from `evaluation/results/offset_validation/COUNT_RETRIEVAL.md` and its CSVs. The score of the B-th key (B =
5n) under `count_ge` at t = 14 has a median of 7 on NCTC (range 2–24), 4 on *P. falciparum* and 145 on *E. coli*.

## 0. Exact formulation of our score (the question added by the review)

- **Rows and tokens.** Each read *u* has two sketch rows, *u*⁺ and *u*⁻ (its reverse complement). For mask *m* and depth 14,
  let *b*ₘ(*r*) be row *r*'s depth-14 prefix under mask *m*. The token is (*m*, *b*ₘ(*r*)); the mask id is part of the token.
- **The oriented-pair score:**
  - same strand: *S*⁺(*u*, *v*) = Σₘ 1[*b*ₘ(*u*⁺) = *b*ₘ(*v*⁺) ∨ *b*ₘ(*u*⁻) = *b*ₘ(*v*⁻)];
  - opposite strand: *S*⁻(*u*, *v*) = Σₘ 1[*b*ₘ(*u*⁺) = *b*ₘ(*v*⁻) ∨ *b*ₘ(*u*⁻) = *b*ₘ(*v*⁺)];
  - *u* ≠ *v*, so same-read pairs (including *u*⁺ with *u*⁻) are excluded;
  - the per-mask OR matches Stage 2's "max over the two row pairings" and `scorer_ablation.y_matrix`.
- **Does it reduce to a standard set-overlap join without changing rankings or ties? Derived: no, not exactly.**
  - An equality join puts one token per mask per record, so it cannot express an OR of two equalities in one overlap.
  - **Closest standard form:** give each read the 1,000-token set *X*ᵤ = {(*m*, +, *b*ₘ(*u*⁺))} ∪ {(*m*, −, *b*ₘ(*u*⁻))},
    and for the opposite strand use *u*'s set against *v*'s strand-swapped set. Then |*X*ᵤ ∩ *X*ᵥ| = OR + AND, where AND counts
    masks on which both row pairings match.
  - **What follows:**
    - *S* ≤ |*X*ᵤ ∩ *X*ᵥ| ≤ 2*S*. A threshold join at *s*_B on the doubled sets is a valid **superset** generator, but it is
      looser, and its order is not ours whenever AND varies between pairs.
    - Exactly, *S* = |*P*ᵤ ∩ *P*ᵥ| + |*N*ᵤ ∩ *N*ᵥ| − |*Z*ᵤ ∩ *Z*ᵥ|, with *Z*ᵤ = {(*m*, *b*ₘ(*u*⁺), *b*ₘ(*u*⁻))}. That is a
      signed sum of three overlaps, which no standard join computes.
  - **Ties:** our ties are on integer counts, and the doubled score splits some of them and merges others. So "equivalent to
    top-k set-overlap join" should not be claimed. "Bounded above by a top-k overlap join on 1,000-token strand-doubled sets"
    is the defensible statement.

## 1. Xiao, Wang, Lin & Shang 2009, *Top-k set similarity joins*

[Xiao et al. 2009](https://doi.org/10.1109/icde.2009.111), ICDE 2009, pp. 916–927.

**How it was read.** [account] of the authors' PDF (Leipzig DBS copy), read in full. The DOI was checked through Crossref (title,
authors and year match).

**Formulation.**
- A top-k self-join over sets of tokens; no threshold is given.
- Measures: Jaccard (the main one), cosine, Dice and unnormalised overlap. The overlap and Dice extensions are described but not
  evaluated.
- Tokens are ordered globally by inverse document frequency, rarest first. Records are canonicalised and processed in ascending
  size, and exact duplicates are removed.

**Candidate generation.**
- Prefix filtering: two records that reach the threshold must share a token within prefixes of length |*x*| − ⌈*t*·|*x*|⌉ + 1.
- Each record has a "prefix event" (record, *p*, bound) in a max-heap. Each step pops the highest bound, probes the inverted
  list of the token at position *p*, verifies the candidates exactly, keeps the best *k* in a min-heap, indexes the record under
  that token and pushes *p* + 1.

**Bounds and threshold.**
- The upper bound on any unseen pair involving *x* at probe position *p* is 1 − (*p* − 1)/|*x*| for Jaccard, and
  **|*x*| − *p* + 1 for overlap**.
- *s_k*, the k-th best similarity so far, never decreases. The run stops when the next event's bound is ≤ *s_k*, which
  guarantees that the heap holds the exact top *k*.
- Initialisation fills the heap from the inverted list of a medium-frequency token.

**Optimisations.**
- Verified pairs are stored in a hash table, only when a second common token lies within both maximum prefixes, so that each
  candidate is verified once (Lemma 3).
- Positional and suffix filtering (from ppjoin) are applied at the current *s_k*.
- Indexing stops once the indexing bound falls below *s_k* (Lemma 4).
- Inverted lists are cut off by an access bound, and events with the same size and *p* are grouped.

**Correctness and complexity.**
- Lemmas 1–4 state the filters. Theorem 1 says the method verifies the minimum number of pairs *for its upper-bounding
  function*; the proof is informal.
- **No complexity bounds are given.**

**Experiments.**
- Data sets: DBLP (*N* = 855k, average set size 14), TREC (348k, 130), TREC-3GRAM (348k, 869) and UNIREF-3GRAM (500k, 373).
  *k* ranges from 50 to 2,500.
- The k-th similarities are not tabulated. From the paper's threshold counts, TREC's are about 0.6–0.8 (the reader's
  inference, not a stated figure).
- Speed-ups over rerunning a threshold join are up to 1.6–3.4×. On DBLP and some 3-gram points it is equal or slower.
- **As *k* grows and the k-th similarity falls, candidates and time grow sharply, because the positional and suffix filters
  weaken.**
- The bounds are tight only when records' prefixes have been probed in parallel.

**For LexicHash (Derived).**
- **Scale of the threshold.** Our sets have 500 tokens, or 1,000 doubled (§0). The overlap at the B-th key is 7 (NCTC median)
  or 4 (*P. falciparum*), which is Jaccard ≈ 0.007 or 0.004. The paper's working range is about 0.6–0.8, and it reports
  degradation as similarity falls. Our setting is far below anything it evaluated.
- **The bound barely moves.** The overlap bound |*x*| − *p* + 1 falls below *s_k* = 7 only at *p* ≥ 494. Every record must
  probe 494 of its 500 tokens, so the dynamic threshold gives almost no pruning. The positional and suffix filters require
  ≥ 7 shared tokens among the remaining ones, which almost every collision can meet.
- **One part is not ruled out.** *[Wording corrected: Addendum 1, item 2.]* Under rare-first ordering, the tokens a record does *not* probe are its *most frequent*
  buckets. Collision volume is dominated by large buckets, so skipping each record's last *s_k* − 1 tokens could remove more
  volume than the token count suggests. **How much is not known**: it would need the share of V(14) that falls only in tokens
  outside both records' prefixes. That is an open, measurable quantity, not a result.
- **Our needs it does not cover:**
  - the strand OR score (§0);
  - the 5n budget expressed in keys;
  - tie behaviour at integer scores.

  Any baseline built from it would rank by the §0 superset score, not ours.

## 2. Fagin, Lotem & Naor 2003, *Optimal aggregation algorithms for middleware*

[Fagin et al. 2003](https://doi.org/10.1016/S0022-0000(03)00026-6) (not read in full), *JCSS* 66:614–656; extended abstract PODS 2001.

**How it was read.** A focused read, as agreed: [account] of the arXiv version (cs/0204046), §§1–8. The lower-bound proofs (§9)
and the end of the CA proof (§8.3) were not read; their theorem statements were taken from the text that cites them. The DOI was
checked through Crossref.

**Model.**
- *N* objects and *m* lists, each holding **every** object with a grade, sorted highest first.
- Sorted access reads the next entry of a list. Random access fetches one object's grade in one list.
- The cost is *s*·*c_S* + *r*·*c_R*. **Internal computation is ignored.**

**Algorithms.**
- **TA:** sorted access in parallel; random access to every grade of each newly seen object; τ = *t*(last grade seen in each
  list); stop when *k* seen objects have *t* ≥ τ. Correct for any monotone *t* (Thm 4.1).
- **NRA** (no random access): keeps lower and upper bounds per object; correct for monotone *t* (Thm 8.4); instance optimal
  among no-random-access algorithms with ratio *m* (Thm 8.5, Cor 8.6).
- **CA:** combines the two.

**Assumptions behind the guarantees.**
- Monotone *t* for correctness.
- **Instance optimality (Thm 6.1):** over all databases, against correct algorithms that make **no "wild guesses"**, i.e. never
  random-access an object before seeing it under sorted access. The ratio is *m* + *m*(*m* − 1)*c_R*/*c_S*, tight for strict
  *t* (Cor 6.2).
- Optimality **against** wild guesses needs strict monotonicity and **distinctness, i.e. no ties within a list** (Thm 6.5).
  It fails for min (Thm 6.4).
- Lower bounds, stated and cited, not read: Thms 9.1, 9.2 and 9.5.

**Which assumptions fail for LexicHash (Derived).**
1. **Objects are pairs, ~*n*², and are never stored.** List *m* in Fagin's sense is "all pairs ordered by *y*ₘ". Within its
   reach, LexicHash's deepest-first traversal of mask *m*'s trie **is** sorted access to that list. Below depth 14 the list is
   all ~*n*² pairs and cannot be materialised; TA stops before reaching it, or must not need it.
2. **Random access is cheap here.** *y*ₘ(*u*, *v*) comes from the sketches in O(1). So TA's access pattern is feasible, and NRA is
   not needed.
3. **Distinctness fails badly.** Grades are integers 0–32, with huge ties. Thm 6.5 does not apply. Thm 6.1, against
   no-wild-guess algorithms only, still does.
4. **For `count_ge` at t = 14** the per-list grade is effectively 1[*y*ₘ ≥ 14]. Then τ stays at its maximum until **every**
   list has passed depth 14, so TA must enumerate all depth-≥ 14 entries: full collision enumeration. This matches
   `candidate_retrieval_log.md` §3.2.
5. **For `expdecay`** (monotone in each *y*ₘ), τ with every list at depth *d* is about *d*·Σ*w*. TA can stop near *d* ≈ 15 for
   the default and must go below 14 for the leave-one-out setting. This uses our boundary scores as average depths of 14.9 and
   9.9; the bound is the crude lockstep one.
6. **The guarantee is weak in practice.** With *m* = 500, TA's optimality ratio is at least *m* = 500 even with *c_R* = 0.
   Instance optimality says no no-wild-guess algorithm over the same lists beats TA by more than that factor, a weak statement
   at this size. The cost model also ignores internal computation, and enumerating a bucket's pairs *is* our cost.

**What it establishes for us (Derived).** *[Corrected: Addendum 1, item 1.]*
- Within the access model "per-mask lists of pairs sorted by *y*", no correct algorithm that only examines pairs it has already
  seen can beat TA by more than about *m*.
- So any real gain has to come from **outside** that model:
  - proposing pairs that sorted access has not yet produced (Fagin's "wild guesses"), e.g. from other masks or from banding;
  - accepting approximation (TA_θ, Thm 6.7).

## 3. Synthesis

**What each paper establishes.**
- **Xiao et al.** give an exact top-k join for sets with a rising threshold and a stopping certificate. It works well when the
  k-th similarity is high (about 0.6–0.8 in their data) and degrades as it falls; no complexity bound.
- **Fagin et al.** prove exact top-k with instance optimality for monotone aggregates, given sorted lists of every object,
  random access, and no wild guesses. The strongest form requires no ties.

**What they do not establish.**
- Neither covers a candidate universe of ~*n*² implicit pairs whose sorted lists must be generated by enumerating buckets.
- Neither covers single-digit overlaps out of 500 (Jaccard ≈ 0.005), our strand-OR score, or integer ties.
- Neither gives a worst-case or output-sensitive bound that applies to us. The review's point stands: "no improvement is known"
  is not "no improvement is possible".

**Is either a credible baseline?**
- **Xiao: yes as a reference, likely not as a saving.** At *s_k* = 7 its prefix bound requires probing 494 of 500 tokens. The
  one effect not ruled out is skipping each record's most frequent buckets, whose share of V(14) is unmeasured. It applies only
  to the §0 superset score.
- **Fagin TA: yes, as the formal statement of what deepest-first per-mask traversal can certify.**
  - For the flat count it reduces to full depth-14 enumeration.
  - For `expdecay` it gives a valid stopping rule, near depth 15 for the default setting.
  - Its optimality only covers algorithms that never guess.

**Open question that follows (not a plan).** *[Corrected: Addendum 1, items 1–2.]* The two readings point to the same boundary. An exact method can only beat
enumeration by (a) proposing candidates outside the per-mask sorted lists, or (b) exploiting bucket skew, as in Xiao's
rare-first ordering. The size of (b) is one measurable quantity: the share of V(14) that lies in tokens outside both records'
prefixes at *s_B*.

## Addendum 1 (17 Dec 2026, after review)

1. **The Fagin conclusion is narrowed.**
   - What is retained: TA's instance optimality (Thm 6.1) bounds an algorithm's access cost relative to TA, within the model of
     per-mask lists of pairs sorted by *y*, and only against algorithms that make no wild guesses. With *m* = 500 the factor is at
     least 500.
   - It does **not** establish that an exact algorithm cannot substantially outperform enumeration.
   - It does **not** establish that every improvement must come from bucket skew or from wild guesses.
   - §2's "So any real gain has to come from outside that model" and §3's "can only beat enumeration by (a) … or (b)" are
     withdrawn. They are replaced by: these are two routes the readings identify, not an exhaustive list.
   - What also stands: for the flat count, TA's certificate in this model requires every list to pass depth 14.
2. **The skipped-volume wording is corrected.** Prefix filtering enumerates a collision only when the shared token lies in the
   prefixes of **both** records. The volume avoided is therefore the collisions whose token lies outside the prefix of **either**
   record, not "outside both". The quantity is measured under `evaluation/PLAN_prefix_filter_volume.md`.
3. **The doubled-set overlap only bounds our score.** It lies between *S* and 2*S*, which justifies it as a superset filter at a
   fixed threshold and nothing more. Its candidate count, and any ranking by it, must be evaluated separately from the strand-OR
   score.
4. **Status.** The literature phase is closed with this log, as amended.
