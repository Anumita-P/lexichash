# Score-aware candidate retrieval for LexicHash: code facts, literature log and analysis

Branch `seed-paper-experiments`, 12 Dec 2026. No experiment was run and nothing was implemented for this file. Facts about our
code are marked **[code]** with the file and lines; statements from papers name the paper and say how it was read; my own
derivations are marked **[derived]** and are claims to be checked, not results.

## 1. What the pair collection actually does

**[code]** `mycode/lexic_hash.cpp`, `get_matching_sets` (L765-808) and `bottom_up_pair_aggregation` (L811-864); the authors'
`LexicHash/LexicHash.py` at upstream commit 39eb919, `get_matching_sets` (L267-302) and `bottom_up_pair_aggregation`
(L305-335). The C++ is a line-for-line port of the Python; the only difference is the budget comparison (below).

- **Trees.** For each mask separately, all sketch rows (n reads, plus n reverse-complement rows when rc is on) start in one
  set. At each depth the sets are split by the next base of the packed 32-mer; parts of size 1 are dropped. The list of
  parts after splitting on the first d bases is stored as `matching_sets[d]` only for d >= min_k. So a group at depth d is
  the set of rows (size >= 2) that share their first d bases under that mask, groups at depth d are nested inside groups at
  depth d-1, and pair (i, j) lies in a depth-d group of mask m exactly when y_m(i, j) >= d.
- **Supplement.** Supplementary Section E, "Algorithm 1" (read from the PDF the user supplied; image of page 11) gives only
  this tree construction. The main text calls it "Supplementary Algorithm C1"; the supplement numbers it Algorithm 1. Pair
  aggregation is described only in main-text Section 2.2, not as pseudocode.
- **Traversal order.** Depth k from max_k (32) down to min_k; inside a depth, masks in index order; inside a mask, groups in
  partition order; inside a group, every ordered pair (i1, i2) of members.
- **Duplicates.** Each ordered pair is mapped to the key (min read, max read, strand), with strand '-' when exactly one row is
  a reverse-complement row and pairs of a read with its own reverse complement skipped. A key already in the map is ignored;
  nothing is counted. The value stored is the depth at first sight, which is max over masks of y_m, because every deeper
  level of every mask is finished before the current one starts. The '+' and '-' keys of one read pair are separate objects.
- **Budget.** The map stops growing as soon as its size equals the budget, possibly in the middle of a group. C++:
  `n_pairs = static_cast<int>(n_seq * alpha)`. Python: `n_pairs = n_seq * alpha` (a float) compared with `==`, so when
  n_seq*alpha is not a whole number the budget never triggers and every pair at depth >= min_k is returned.
- **What the pool is.** With k* the depth at which the budget fills: every key with max-y > k*, plus an arbitrary subset
  (by mask, group and index order) of keys with max-y = k*. That is an exact top-T by max-y with arbitrary tie-breaking,
  where T counts strand keys.
- **Work.** Every pair sighting is of a key already in the map or of a key that is then added, and the map never exceeds T
  keys, so sightings are at most 2 * T * m * (max_k - min_k + 1) per strand combination [derived from the code; it matches
  the paper's O(n m k_max + T m k_max), Section 2.2]. Without a budget the work is the sum over masks and depths of
  |G|(|G|-1), which has no bound better than quadratic (one deep group of g rows costs g^2 at every depth it spans).
- **Scores.** The C++ returns only the pool. `evaluation/scorer_ablation.py` (L99-147) then computes, for any pair and mask,
  y_m = shared prefix length of the two packed 32-mers (from their XOR), the strand-aware value being the larger of the two
  row combinations, and applies max, exp-decay, top-k mean, count of y >= t and the likelihood-style sum. These y values
  run from 0 to 32, so they include matches shorter than min_k.

## 2. Literature log

Each entry: citation; how it was read; algorithm; assumptions; complexity; guarantees; limitations; how it differs.

### 2.1 Fagin, Lotem & Naor 2003, threshold algorithm

[Fagin 2003](https://doi.org/10.1016/S0022-0000%2803%2900026-6), J. Comput. Syst. Sci. 66:614-656. Read in full from the
arXiv version cs/0204046 (39 pages; the Section 8.2-8.4 proofs on CA skimmed).

- **Model.** N objects; m lists, each holding every object once with grade x_i in [0, 1], sorted in descending grade.
  Sorted access reads the next entry of a list; random access returns one object's grade in one list. Cost
  s*c_S + r*c_R. Aggregation t is monotone if raising any grade never lowers t.
- **FA.** Sorted access in parallel until k objects have been seen in every list; random access for the rest; return the
  best k. Correct for monotone t; cost O(N^((m-1)/m) k^(1/m)) with high probability only if the list orders are
  independent.
- **TA.** Sorted access in parallel; on each object seen, random access to all other lists and compute t; keep the best k.
  Threshold tau = t(bottom grade seen in each list). Halt once k seen objects have grade >= tau. Theorem 4.1: correct for
  every monotone t. Theorem 4.2: bounded buffers (only the current top k and the list cursors), at the price of repeated
  random access to objects already seen. Lockstep is not needed (footnote 6): lists may be read at different rates or in
  batches.
- **Guarantees.** Theorem 6.1: for monotone t, TA is instance optimal over all correct algorithms that make no wild
  guesses (no random access to an object before seeing it by sorted access), over all databases, with optimality ratio at
  most m + m(m-1) c_R/c_S. Corollary 6.2: for strict t this ratio is exact and best possible. For max the ratio is m and a
  simple algorithm with at most m k sorted accesses and no random access finds the top k. Theorem 6.4: with wild guesses
  allowed, no algorithm is instance optimal (ties are the reason). Theorem 6.5: with strictly monotone t and no ties in any
  list, TA is instance optimal even against wild guesses, ratio c m^2.
- **Variants.** TA_theta (Section 6.2): stop when k objects have grade >= tau/theta; the output is a theta-approximation
  (theta t(y) >= t(z) for every returned y and unreturned z); stopped early, TA reports theta = tau / (k-th grade).
  TA_Z (Section 7): lists without sorted access enter the threshold with grade 1. NRA (Section 8.1): no random access;
  keeps worst (missing grades = 0) and best (missing = bottom grade) bounds; returns the top k objects without grades;
  instance optimal among algorithms without random access, ratio m. CA (Section 8.2): random access every h = c_R/c_S
  sorted-access rounds.
- **Limits.** Instance optimality is relative to other algorithms on the same instance, not an absolute cost bound. Ties
  weaken it (Theorems 6.4, 6.5). The ratio grows as m^2.
- **Differs from the others.** The only paper here whose guarantees are proved for every monotone aggregation and every
  database; it treats objects as given, not as pairs to be generated.

### 2.2 Xiao, Wang, Lin & Shang 2009, top-k set similarity join

[Xiao 2009](https://doi.org/10.1109/icde.2009.111), ICDE, pp. 916-927. Read through a fetch tool's account of the full
text (author PDF), asking for the algorithm, bounds and guarantees.

- **Problem.** Return the k most similar record pairs (Jaccard, cosine, Dice; overlap) from one collection of token sets,
  without a threshold. Objects are pairs, as in our case.
- **Algorithm (topk-join).** Tokens get a global order (rare first). Each record's prefix grows one token at a time; each
  growth step is an event in a max-heap keyed by the similarity upper bound of any pair first meeting at that prefix
  position (Jaccard: 1 - (p-1)/|x|). On an event, probe the inverted list of the new token, compute the exact similarity
  of each partner (size-filtered), keep the top k, then index the token. Stop when the next event's bound is <= the k-th
  similarity.
- **Guarantees.** Exact top-k. Progressive: any held pair whose similarity is at least the next event's bound can be
  output at once. Each candidate is verified at most once (a hash table of verified pairs).
- **Complexity.** No asymptotic bound; experiments only (verifications per record 13.3 at k = 500, 397.8 at k = 2,500 on
  TREC).
- **Assumptions and limits.** Records are sets; similarity monotone in overlap; a global token order; bounds only useful
  when part of each record is unseen. Index-reduction lemmas need records processed by size.
- **Differs.** The closest structural analogue: exact top-k over pairs generated through shared index entries, with an
  explicit bound for pairs not yet generated. Its bound comes from prefix position in one record, not from a per-list
  threshold.

### 2.3 Theobald, Weikum & Schenkel 2004, probabilistic top-k

[Theobald 2004](https://doi.org/10.1016/B978-012088469-8.50058-9), VLDB, pp. 648-659. Read through a fetch tool's account of
the full text.

- **Algorithm.** Sorted access only (TA-sorted, i.e. NRA style) with worstscore/bestscore per candidate. A candidate is
  dropped when the predicted probability that its unseen grades lift it above the k-th worstscore is below epsilon
  (0.1 by default). Unseen grades are modelled as uniform (Chernoff-Hoeffding bounds), Poisson, or by convolved per-list
  histograms (most accurate).
- **Guarantee.** Each wrong drop has probability at most epsilon for the conservative variant; precision bounded through a
  binomial model. Not established for the faster variants; no run-time guarantee.
- **Assumptions.** Independent grades across lists; a correlation-aware Chernoff variant gives weaker bounds. Ties (discrete
  scores) hurt the predictions (Imdb precision 0.71).
- **Differs.** Trades exactness for speed with a per-candidate error probability, not a theta factor.

### 2.4 Akbarinia, Pacitti & Valduriez 2011 (best position) and its corrigendum

[Akbarinia 2011](https://doi.org/10.1016/j.is.2011.03.010) (not read in full), Inf. Syst. 36:973-989. Full text blocked at
both HAL copies; read only the corrigendum (Crossref erratum 10.1016/j.is.2015.04.001; author copy).

- **Corrigendum.** BPA needs random access that also returns an object's position in the list. Fagin et al.'s model returns
  only the grade, so BPA is outside the class covered by their Theorem 6.1, whose proof stands.
- **Relevance.** Low for us: positions inside a LexicHash level are arbitrary because of ties.

### 2.5 IR dynamic pruning (not read)

[Broder 2003](https://doi.org/10.1145/956863.956944) (not read in full; WAND) and
[Ding 2011](https://doi.org/10.1145/2009916.2010048) (not read in full; block-max WAND) answer one query against a document
collection, document at a time, using per-list (or per-block) score maxima. Our problem is a self-join over all pairs, which
is the setting of Section 2.2, so I did not pursue them; their block-max idea is the same as a per-group upper bound.

### 2.6 Li 2016, minimap

[Li 2016](https://doi.org/10.1093/bioinformatics/btw152), Bioinformatics 32:2103-2110. Read in full (arXiv 1512.01801).

- **Hits.** A minimizer hit is (h, x, i, i'): shared minimizer h, relative strand x, positions i in the query and i' in the
  target. Same strand: key i - i'; opposite strand: key i + i'.
- **Noisy offsets and drift.** Two hits are epsilon-away if their keys differ by less than epsilon (500 bp by default).
  Hits are sorted by (target, strand, key) and grouped by single linkage, so a cluster may drift along the diagonal by up to
  epsilon per step (the method's tolerance for accumulated indels). Single linkage can admit non-colinear hits, so the
  final set is the longest increasing (colinear) subsequence of each cluster.
- **Competing clusters.** Every cluster that passes the filters is reported as its own mapping (at least 4 hits and 100
  matching bases for read overlap); there is no choice between clusters at this stage. Miniasm later keeps the longest
  overlap per read pair.
- **Inspired by** the Hough transform (via Sovic et al. 2015). No formal guarantee.

### 2.7 Li 2018, minimap2

[Li 2018](https://doi.org/10.1093/bioinformatics/bty191), Bioinformatics 34:3094-3100. Read in full (arXiv 1708.01492v5).

- **Chaining.** Anchors (x, y, w) sorted by x; f(i) = max(max_{j<i} f(j) + alpha(j, i) - beta(j, i), w_i), with alpha the
  matching bases added and beta(j, i) = gamma_c((y_i - y_j) - (x_i - x_j)), infinite if y_j >= y_i or the distance exceeds
  G. gamma_c(l) = 0.01 * w_bar * |l| + 0.5 log2 |l| (0 for l = 0). So drift (the change of diagonal) is penalised
  linearly plus logarithmically instead of thresholded. O(N^2) exact; a heuristic that looks back at most h = 50
  predecessors gives O(hN) and "almost always" the optimum.
- **Competing offset clusters.** Backtracking from anchors in decreasing f, each anchor used once, gives all chains.
  Primary chains are those overlapping no better chain by 50% or more of the shorter on the query; the rest are secondary.
  mapQ = 40 (1 - f2/f1) min(1, m/10) log f1, with f2 the best secondary score.
- **Error estimate.** Divergence epsilon_hat = (1/k) log(n/m) from n seeds and m chained, assuming a Poisson substitution
  process and independent k-mers (stated to be violated by clustered errors and minimizer sampling).
- **Misplaced anchors.** Filtered if they imply a > 10 bp insertion and a > 10 bp deletion together, or a long terminal gap.
- **Differs from minimap.** Gap-cost DP instead of single linkage plus colinear subset; explicit primary/secondary choice
  between competing chains.

### 2.8 LSH amplification

[Leskovec 2014](https://doi.org/10.1017/CBO9781139924801), Mining of Massive Datasets, chapter 3. Read through a fetch
tool's account of a course copy of the chapter (edition not stated on the copy; Section 3.9 not reached).
Gionis, Indyk & Motwani 1999, VLDB pp. 518-529 (no DOI found), read through a fetch tool's account of the full text.

- **AND of r functions:** a (d1, d2, p1, p2)-sensitive family becomes (d1, d2, p1^r, p2^r)-sensitive. **OR of b:**
  (d1, d2, 1-(1-p1)^b, 1-(1-p2)^b). Bands of r rows, b bands: a pair of Jaccard s becomes a candidate with probability
  1 - (1 - s^r)^b; threshold about (1/b)^(1/r). Constructions can be cascaded.
- **Gionis et al.** g_j = concatenation of k hash functions (AND), l tables (OR); k = log_{1/p2}(n/B), l = (n/B)^rho with
  rho = ln(1/p1)/ln(1/p2); success probability at least 1/2 - 1/e per query, amplified by repetition; buckets capped at B;
  a query stops after c*l points.
- **Assumptions.** The hash functions are drawn independently, so for a fixed pair the collision events are independent.
  The guarantees are probabilistic and about near versus far points; there is no exact top-k.

## 3. Does the threshold algorithm carry over?

### 3.1 The mapping [derived]

| TA notion | LexicHash |
|---|---|
| object | a strand-labelled read pair (i, j, s); N = 2 * C(n, 2) with rc, C(n, 2) without |
| list m, grade x_m | mask m, y_m(i, j, s) in {0, ..., 32} (the larger of the two row combinations for s) |
| sorted access | the prefix tree of mask m read from depth 32 down: the pairs whose deepest shared node (lowest common ancestor) is at depth d are exactly those with y_m = d. Enumerating, at each node, only pairs from different children gives each pair once per list, level by level, without the repeats the current code makes |
| bottom grade after finishing level d of list m | d - 1 for every pair not yet seen in that list; while level d is in progress, d |
| random access | y_m(p) from the XOR of the two stored 32-mers: O(1) per mask, exact, defined for every pair including y < min_k |
| no wild guesses | satisfied: a pair is scored only after it appears in some group |

Sorted access in batches of equal grade is allowed: TA's correctness (Theorem 4.1) needs only that every unseen object's
grade in list m is at most the list's bottom grade, and the paper says lockstep is not required.

### 3.2 Upper bound on every pair not yet retrieved [derived]

After finishing level d in every list, every unseen pair has y_m <= d - 1 in every m, so for any monotone score f its score is
at most f(d-1, ..., d-1). This is TA's threshold, and it is valid for:

- **max y:** f(d-1, ...) = d - 1;
- **mean of the top K:** d - 1;
- **exp-decay over the top K with weights w_k >= 0:** (d - 1) * sum_k w_k (about 50 (d - 1) for decay 0.02 over 500 masks);
- **count of y >= t:** m if d - 1 >= t, else 0;
- **the likelihood-style sum:** monotone too.

All of these are monotone because each is a non-negative weighting of order statistics of y, and every order statistic is
non-decreasing in every coordinate. So TA with this sorted and random access returns an exact top-T for each of them.

### 3.3 The three guarantees, kept apart [derived]

- **G1, exact top-T under the score used to collect pairs.** The current code gives this for max y only, with arbitrary
  ties at k* (Section 1). It is the max case of TA, for which Fagin et al. note at most m k sorted accesses suffice and no
  random access is needed. Our scores are not max, so G1 for max y says nothing about them.
- **G2, the best T under score f among C(t) = the pairs that share a node at depth >= t in at least one mask.** Achievable
  deterministically: enumerate all such pairs (the original pipeline without a budget, down to t) and score each one. With
  TA's stopping rule one can stop earlier, at the first level d where the T-th score is >= f(d-1, ..., d-1).
- **G3, the best T under f among all pairs.** Equivalent to G2 when the T-th score is >= f(t-1, ..., t-1), because every pair
  outside C(t) is bounded by that value. This condition is checkable at the end of each run, so G3 can be certified per run
  but not promised. If the score ignores matches shorter than t (y replaced by y * [y >= t]), every pair outside C(t)
  scores 0 and G2 = G3 up to ties at 0.

**Where the guarantee breaks.** If the stopping level falls below min_k, the trees hold no lower levels, so sorted access
cannot continue: the result is G2 for t = min_k, not G3, unless the certificate holds. The fixes are to record lower levels
(more memory and more pairs) or to define the score on truncated y.

### 3.4 The computational bound [derived]

Let D(d) be the set of distinct pairs with max-y >= d. Stopping at level d_s, TA makes at most sum_m |{p : y_m(p) >= d_s}|
sorted accesses (<= m |D(d_s)|) and m |D(d_s)| random accesses, plus O(n m k_max) for the trees. So the cost is
O(n m k_max + m |D(d_s)|), output-sensitive in |D(d_s)|, not in T.

- **For max y,** d_s = k* and |D(k*)| is about T: the current algorithm.
- **For the mean of the top 100 (and the decays),** the threshold at level d is about d, while a pair's score is far below
  its max-y. TA must therefore descend to about the T-th score s_T (d_s <= s_T + 1), and |D(s_T)| counts every pair whose
  single best mask reaches s_T. Under 500 masks that can be many times T, and in the worst case (a repeat shared by g
  reads) it is quadratic.
- **No better deterministic bound** comes from Fagin et al.: instance optimality bounds TA against other algorithms on the
  same instance, and with m = 500 and c_R about c_S the ratio m + m(m-1) c_R/c_S is about 250,000, so it is no practical
  guarantee.
- **The threshold is loose for a structural reason:** it assumes an unseen pair may sit at the bottom grade in all 500
  lists at once, while for a fixed pair the 500 masks are independent draws, so a pair with max-y < d almost never has a
  top-100 mean near d. This is the gap a probabilistic bound (Section 2.3) could close, with a better-founded independence
  assumption than in IR, but it would give a probabilistic, not exact, guarantee.

**Measurable without new runs.** Whether exact retrieval is affordable comes down to |D(d_s)| / T, the T-th score s_T, and
the collision volume V(t) = sum_m sum over nodes at depth t of C(|G|, 2). All three can be computed from the existing
all-pairs y matrices and trees; this is the first thing to measure once design is allowed.

### 3.5 Group-size weighting [derived]

If the grade of pair p in mask m becomes phi(node), a function of the depth and size of the deepest node the two reads
share:

- **Random access** needs the size of that node: a lookup table from (mask, depth, prefix) to size, O(1) per query, with
  memory up to m * (rows) * (max_k - min_k + 1) entries.
- **Sorted access by depth is no longer sorted by grade:** a small node at depth 15 can outrank a large node at depth 32.
  Processing nodes of each mask in descending phi (a priority queue over nodes), and emitting only pairs whose lowest
  common ancestor is that node, restores sorted access, because each pair has exactly one such node per mask. TA then
  stays exact for any monotone aggregation of the phi grades.
- **Nodes shallower than min_k are not recorded,** so their phi enters the threshold unless phi is defined as 0 there.
  Inverse-frequency weights make small shallow nodes heavy, so without that truncation the bound would stay high.
- **The meaning changes:** exactness is with respect to the weighted score. It does not make the unweighted score's top T
  cheaper to find.

### 3.6 Duplicates and correlated masks [derived]

- **Duplicates.** With rc, one strand-labelled pair has two row combinations per mask; under level-by-level access it can
  appear twice in one list, first at its true grade. TA tolerates repeats; memoising seen pairs avoids repeated random
  access but gives up TA's bounded-buffer property (memory grows with |D(d_s)|).
- **Ties.** All grades are integers, so the output is exact only as a set above the T-th score; pairs equal to it are an
  arbitrary subset (Fagin et al. likewise break ties arbitrarily; their wild-guess results need no ties).
- **Correlated masks.** TA's correctness never assumes independence; correlation only changes how deep TA must go. For a
  fixed pair, the masks are independent random draws, so per-pair y values are i.i.d. This matters for probabilistic
  variants and LSH analysis, not for exactness.

## 4. Fallback: second-mask refinement as an AND-construction [derived]

Splitting a large group G (depth d, mask a) by each member's depth-d' node under mask b emits only pairs that also share
d' bases under b. Each row's node is its 32-mer shifted right by 2(32 - d'), so the split costs O(|G|) per extra mask.

- **Expected pairs emitted:** the sum over pairs in G of q_p(d') = P(y_b >= d' | p). This is the AND-construction: for a
  fixed pair, masks are independent, so the probability is a product.
- **Chance collisions** (small q) are removed almost entirely, which is a large reduction.
- **True overlaps** with moderate q lose a fraction 1 - q of their emissions. OR-ing r second masks restores recall
  1 - (1 - q)^r at r times the cost: the banding S-curve.
- **No reduction where it matters most.** Pairs that share a repeat, or that look alike through composition (low-complexity
  AT runs), have high q under many masks, so the refinement keeps them. Those are plausibly the pairs that fill the
  budget.
- **Guarantee.** None of exactness: it is a probabilistic filter with per-pair recall 1 - (1 - q)^r.

Whether it gives a useful reduction depends on how much of each large group is chance collisions and how much is
systematic. That is measurable from the existing trees (group composition by true and false pairs, and q from each pair's
y vector), not from the literature.

## 5. Answer to the main question

An exact, score-aware retrieval exists: TA with level-by-level sorted access from the prefix trees and O(1) random access
returns the exact top T under max y, top-k means, exp-decay, counts and inverse-frequency-weighted variants, with ties at the
boundary arbitrary. Over all pairs (G3) this holds when the run either reaches the needed level or passes the end-of-run
certificate. Its cost is O(n m k_max + m |D(d_s)|).

It does not come with a useful worst-case bound: for scores other than max y, the stopping level sits near the T-th score,
and the number of pairs reaching that level in some mask is not bounded by any function of T. The weaker guarantees that do
hold are:

1. G2 exactly, deterministically, for any t >= min_k;
2. G3 certified per run (T-th score >= f(t-1, ..., t-1)), or always for scores truncated at t;
3. an anytime theta-approximation (Fagin et al. TA_theta): stopping at level d under a work budget, every returned pair
   scores at least 1/theta of any unreturned pair, with theta = f(d-1, ..., d-1) / s_T reported;
4. probabilistic pruning, using the independence of masks for a fixed pair, with a stated per-pair error probability.

Which of these is affordable is an empirical question about |D(d)|, s_T and V(t) on our data, which comes before any design.

## 6. Per-mask frontiers (added 12 Dec, after review) [derived]

**Validity.** If mask i has been read completely down to level d_i, every pair not yet seen has y_i <= d_i - 1, so its score
is at most U = f(d_1 - 1, ..., d_m - 1). This is TA's threshold as Fagin et al. define it (the bottom grade of each list), and
their footnote 6 says correctness does not need lockstep access. The bound is valid.

**Usefulness.** All our scores are symmetric in the masks (they depend on the sorted y values only), so U depends only on the
multiset of frontiers, and the masks with the highest frontiers dominate it:

- **max y:** U = max_i d_i - 1, so every mask must reach the same level. Per-mask frontiers cannot help.
- **count of y >= t:** U > 0 while any mask is above t, so again every mask must reach t.
- **mean of the top K:** U is the mean of the K highest frontiers (minus 1). Leaving j masks unread (frontier 32) forces the
  others down to a level e with j <= K (s - e) / (32 - e) for a target bound s. With K = 100, s = 18, e = 16, that is j <= 12:
  sparing about 12 masks costs pushing about 488 masks two levels deeper.
- **exp-decay over sorted y:** the same, with the heaviest weights on the highest frontiers.

The cost of reading a mask grows steeply as its level drops (Section 6.1), so equal frontiers should be close to the cheapest
way to reach a given U when masks cost about the same. Per-mask frontiers pay off only if a few masks are far more expensive
than the rest (for example, masks whose minima fall in a repeat), and only for top-K-type scores, and only for up to about
K(s - e)/(32 - e) such masks. The threshold itself cannot be tightened without information beyond sorted access: a pair with
y_i = d_i - 1 in every mask is possible, so the bound is attainable.

### 6.1 A rough scaling estimate under a null model (hypothesis, to be measured)

The algorithm's cost is m |D(d_s)|, with D(d) the pairs whose best mask reaches d. Brute force (score all pairs, as our
all-pairs evaluation does) costs m C(n, 2). Exact retrieval is worth having only if |D(d_s)| is far below C(n, 2).

For two unrelated reads of length L, the lexicographic minima under a random mask share about log4(L) leading bases with
every read (each read has about L candidate starts), so roughly P(y >= d) ~ 4^(log4 L - d) per mask and
P(max over m masks >= d) ~ m 4^(log4 L - d). Then |D(d)| ~ C(n, 2) m 4^(log4 L - d) + (true pairs), which falls to about n
pairs when d ~ log4(n m L / 2). For L = 10 kb and m = 500, that is about 16 at n = 1,000 and about 19 at n = 113,000 (the
full E. coli set). Each level below that multiplies the work by about 4.

So, roughly: exact top-T under the new scores stays near-linear only when the T-th score s_T is at least about
log4(n m L / 2). On HiFi reads true pairs average y about 32 over the top 100 masks, which suggests this holds there; on
CLR and Nanopore reads s_T may sit below it. Composition bias (AT-rich reads share more of their minima) raises the null
rate and so the level needed. This estimate ignores repeats and composition and is only a guide to what to measure.

### 6.2 Measurements that decide it (all from existing results, none run yet)

1. |D(d)| for each d, against T and C(n, 2).
2. The T-th score s_T for each score of interest.
3. The collision volume V(d) = sum over masks and depth-d nodes of C(|G|, 2), and how much of it comes from a few large
   groups.
4. Redundancy: pair sightings per distinct pair, split into within-mask repeats (removed by enumerating only pairs whose
   lowest common ancestor is the node) and across-mask repeats (inherent; with memoisation a repeat costs a lookup, not m
   random accesses).
5. Per-mask cost to reach each level, to see whether a few masks are far more expensive than the rest (Section 6).
6. Whether the end-of-run certificate (s_T >= f(min_k - 1, ...)) holds on each data set.

## 7. Addendum 2 (12 Dec, second review): the four checks, with proofs from the code [derived]

Earlier sections are left as written. Section 6 was added after the first review; its only later edit corrected two
arithmetic values (18 and 21 to 16 and 19; commit 44e676a).

**A. Each pair is emitted once per mask, at its own grade.** In `get_matching_sets` the loop variable k is a 0-based base
index: parts made by splitting on base k share their first k + 1 bases and are stored as `matching_sets[k + 1]`. So a stored
node at depth d holds the rows (at least 2) sharing their first d bases. A row pair with y_m = d < 32 shares its first d bases
and differs at base d + 1, so it lies in exactly one depth-d node v and in two different children of v. Emission at v of the
pairs from different children therefore lists each pair with y_m = d exactly once, by uniqueness of the lowest common
ancestor in a trie. The stored children omit singletons, so the cross-child pairs of v are all pairs of v minus the pairs
inside each stored child: C(|v|, 2) - sum_c C(|c|, 2), enumerated by taking v's members and their child labels. A pair with
y_m = 32 lies in one depth-32 node, whose members all share 32 bases (no children), so it is emitted there once. Pairs with
y_m < min_k are never emitted. Reading levels 32, 31, ... therefore lists every pair with y_m >= min_k in non-increasing
grade, each once.

**B. Strand and reverse-complement consistency.** With reverse complements, row i is read i and row i + n its reverse
complement. Key (i, j, '+') arises from row pairs (i, j) and (i + n, j + n); key (i, j, '-') from (i, j + n) and (i + n, j).
Define the grade of a key in mask m as the larger y_m of its two row pairs. In descending-level reading, the first emission of
a key in mask m is at that larger value, and a second emission (if the other row pair also reaches min_k) comes later at a
level no higher. Random access in `scorer_ablation.py` `y_matrix` (L109-116) computes y_same = max(prefix(S[a] ^ S[b]),
prefix(S[a+n] ^ S[b+n])) and y_opp = max(prefix(S[a] ^ S[b+n]), prefix(S[a+n] ^ S[b])): the same maximum over the same row
pairs. Without reverse complements there is one row pair per key and both sides use prefix(S[a] ^ S[b]). Sorted and random
access therefore agree. Both use the same packed values, so padding bases count the same way in both (the score
definition includes them; this is a property of the score, not an inconsistency).

**C. Which scores are monotone, checked against `apply_scorers` (L131-147).** max y: the largest order statistic.
exp-decay: sum over the top K sorted y with weights (1 - decay)^k >= 0. mean of the top K: sum of the K largest / K.
count of y >= t: sum of indicators. The likelihood-style score is sum over masks of 4^max(0, y_m - min_k): a sum of
non-decreasing functions of each y_m, so monotone. It is not a likelihood ratio; a true likelihood ratio would need its own
check. Its value for a pair with every y_m < min_k is m, not 0, so the certificate of Section 3.3 must use f(min_k - 1, ...)
= m for it. Each order statistic is non-decreasing in every coordinate, so each of these is coordinate-wise monotone.

**D. Operation count.** With R rows (n, or 2n with reverse complements):
- trees: O(R m k_max);
- sorted access to level d_s: each (row pair, mask) with y_m >= d_s is emitted once (A), so at most 2 emissions per key per
  mask: E <= 2 m |D(d_s)| emissions, each O(1) for key normalisation plus an expected O(1) hash-set lookup, plus O(number of
  children) per node visited, which is within the tree cost;
- random access, with a hash set of seen keys: 2m prefix computations per new key, 2 m |D(d_s)| in all; without the set
  (Fagin et al.'s bounded-buffer TA) up to 2m per emission, i.e. O(m^2 |D(d_s)|).
- total with memoisation: O(R m k_max + m |D(d_s)|), memory O(|D(d_s)|) for the set. D counts strand keys.

**Probabilistic thresholding: what independence does and does not give.** The C++ draws every base of every mask
independently and uniformly from one seeded generator (`get_masks`), so for one fixed pair the 500 values y_m are i.i.d.
draws whose common distribution depends on that pair. Three limits follow. (1) For a pair never emitted, sorted access gives
only "y_m <= d_m - 1 for every m", so a tail bound needs a model of the distribution of y for pairs of a given kind, which
the data do not supply directly. (2) Grades of different pairs are dependent (pairs sharing a read share its minima), so a
per-pair error probability does not add up independently; a union bound over up to C(n, 2) unseen pairs needs a per-pair
error far below 1/C(n, 2) to say anything about the whole output. (3) Integer grades give many ties, which Theobald et al.
report as harming their predictions. These are reasons to treat probabilistic pruning as a separate, later question.

**Scheduling the per-mask frontiers.** Section 6 shows that for scores symmetric in the masks the bound is set by the
highest frontiers, so no schedule can leave many masks behind: none for max y or counts, and at most about
K(s - e)/(32 - e) masks for top-K-type scores. The useful scheduling question is therefore narrow: whether a few masks are
much more expensive than the others, which measurement 5 of Section 6.2 answers.

## 8. Measured workload (added 12 Dec, batch 45; measurement of existing data only)

Data: 41 NCTC sets (CLR), 12 real E. coli sets (6 HiFi, 6 Nanopore) and the real P. falciparum set, mask seed 1, 500 masks,
T = 5n strand-labelled pairs (the pipeline's budget; T = n reported for comparison). Sketches were regenerated with the stored
runs' binary and settings and reproduce their stored AUPRC exactly (largest difference 3.3e-16). Costs are operation counts,
not timings. Tables: `evaluation/results/batch45/` (`by_kind.md`, `per_dataset.md`, raw `per_dataset/*.json`).

**Medians per read type, T = 5n** (D = distinct pairs at the stop level, or at 14 when the certificate fails; K = (pair, mask)
incidences; E = row-pair emissions, i.e. the work of the once-per-mask enumeration of Section 7A; U = what the current code
visits, nested groups):

| type | score | certificate | stop level | D/T | K/T | E/T | U/T | across-mask repeats | nesting repeats | top-5 masks' share |
|---|---|---|---|---|---|---|---|---|---|---|
| CLR (41) | max y | 41/41 | 16 | 1.06 | 6.3 | 6.3 | 33.8 | 0.82 | 0.82 | 0.021 |
| CLR (41) | mean of top 100 | 0/41 | - (14) | 3.04 | 13.7 | 13.7 | 68.7 | 0.76 | 0.80 | 0.023 |
| CLR (41) | exp-decay 0.02, all | 0/41 | - (14) | 3.04 | 13.7 | 13.7 | 68.7 | 0.76 | 0.80 | 0.023 |
| HiFi (6) | every score but the count | 6/6 | 32 | 2.64 | 497 | 650 | 650 | 0.995 | 0 | 0.011 |
| Nanopore (6) | max y | 6/6 | 32 | 1.79 | 14.8 | 14.9 | 14.9 | 0.88 | 0 | 0.018 |
| Nanopore (6) | mean of top 100 | 6/6 | 15 | 4.75 | 85.6 | 88.6 | 733 | 0.94 | 0.88 | 0.025 |
| Nanopore (6) | exp-decay 0.02, all | 6/6 | 17 | 3.04 | 67.6 | 69.6 | 563 | 0.95 | 0.88 | 0.023 |
| P. falciparum (1) | max y | pass | 26 | 1.07 | 1.4 | 1.4 | 5.6 | 0.24 | 0.73 | 0.26 |
| P. falciparum (1) | mean of top 100 | fail | - (14) | 94.3 | 120 | 120 | 279 | 0.22 | 0.57 | 0.14 |

Reverse-complement pairing repeats (1 - K/E) were 0.24 on HiFi at level 32 and at most 0.035 elsewhere; self pairs of a read
with its own reverse complement were 6% of the P. falciparum tree volume at level 26 and under 1% elsewhere.

**1. Does exact retrieval stay in the O(n m k + m |D|) regime?** For CLR, HiFi and Nanopore, yes in distinct pairs: |D| at the
stop level (or at 14) is 1.1 to 5.5 times T. The work is not set by |D| but by how often each pair is rediscovered:
76-99.5% of (pair, mask) incidences are repeats across masks (on HiFi a pair at level 32 appears in about 190 of 500 masks),
and in the current nested enumeration a further 80-88% of visits repeat the same pair within a mask. Measured in emissions per
T, exact retrieval under the mean of the top 100 costs 13.7 on CLR (within grouped pairs), 89 on Nanopore and 650 on HiFi,
against 34, 15 and 650 for what the current max-y code visits. So on CLR it costs less than the current code (once-per-mask
enumeration removes the nesting), on HiFi the same, on Nanopore about 6 times more. P. falciparum is the exception: |D(14)| is
94 times T, and exact retrieval costs about 21 times the current code's visits.

**2. Do a few masks do disproportionate work?** Not on CLR, HiFi or Nanopore: the 5 heaviest of 500 masks carry 1.1-2.5% of
emissions (uniform would be 1%), the heaviest mask 1.3-3.3 times the median. On P. falciparum, yes: 14% (level 14) to 26%
(level 26), the heaviest mask 43-125 times the median, Gini 0.54-0.62. Per-mask scheduling (Section 6) could therefore matter
only on such genomes.

**3. Where does the certificate hold?** HiFi and Nanopore: every score, every set. CLR: max y, the count and the
likelihood-style score on 41/41; the mean of the top 100 and the all-masks decay on 0/41, the top-100 decay on 1/41. P.
falciparum: max y, the count and the likelihood-style score only. With T = n, CLR passes for the top-100 decay on 41/41 and the
all-masks decay on 14/41, still 0/41 for the mean of the top 100.

**Why CLR fails, and why it matters less than it seems.** With T = 5n, the budget exceeds the true pairs (true pairs / T,
median 0.64), so the T-th score falls among false pairs (mean of top 100: 8.2 on NCTC1080 against the bound 13), and pairs that
share no group cannot be bounded below 13. But 99% of true pairs (at least 96% in every set) lie inside the grouped set, and
exact retrieval within it (guarantee G2) needs only 3.0 times T distinct pairs. The failure is about ranking false pairs at
the bottom of the budget, not about missing true ones.

**Decision rule: what is behind the large |D|/T.** Only P. falciparum has a large ratio. There, at level 14, 53% of pair
emissions come from large groups (10 or more reads) whose pairs are mostly not recorded overlaps and whose shared prefix is
not low complexity by a crude test (a base at 75% or more, A+T or G+C at 90% or more, or a period of 1-3 at 80% or more):
repeat-like, by that test; 45% from small groups; 1.5% from flagged low-complexity groups. *[The low-complexity / repeat-like split is withdrawn: the test decoded values as mask ranks; see Section 10.]* Its truth comes from minimap2, which
the original authors call possibly far from perfect, so some of these may be unrecorded overlaps. On CLR 99% of the volume at
level 14 is in small groups; on HiFi 57% is in large groups of mostly overlapping pairs (genuine), 39% in small groups.

**Model against observation.** The null model of Section 6.1 predicted that false pairs reaching a level in some mask number
about n at levels 15.5-16.8 (median per type). Observed: 19 on CLR (range 16-30), 31 on P. falciparum and 32 on HiFi and
Nanopore. 25-52% of those false pairs have a recorded overlap below the 0.2 threshold, which the model leaves out; repeats and
composition are also outside it. The prediction is not supported as it stands.

**Reading.** Exact score-aware retrieval is practical on HiFi and Nanopore (certified, |D| a few times T) and, in the
within-groups form, on CLR; its cost there is dominated by rediscovery across masks, which is a constant factor per pair rather
than a growth in |D|. It is not practical as is on P. falciparum, where repeat-like large groups and a few heavy masks dominate;
that is the case for bounded group expansion or a different traversal. Limits: one mask seed; T counts strand-labelled pairs;
real-read truth from unique mappings and P. falciparum truth from minimap2; the composition test is crude; operation counts are
not run times.

## 9. Independent audit of the Section 8 definitions (added 12 Dec, after the third review)

**What was audited.** `evaluation/audit_retrieval_workload.py` recomputes, from the sketches alone, every quantity of
Section 8 that the certificate and |D|/T rest on, by a different route from `keyscore.c` and the prefix trees: for each read
i, numpy XOR of its 500 sketch values against every later read (both row pairings with reverse complements), shared prefix
length from the bit length, then counts and sorts per key. Definitions, as used by both routes:

- key = (read i < read j, strand); with reverse complements, strand '+' takes the max over masks of the (fwd, fwd) and (rc,
  rc) pairings, '-' the max of (fwd, rc) and (rc, fwd), the same pairing rule as the C++ aggregation;
- grade of a key in a mask = that max; D(d) = keys whose best grade is >= d; K(d) = (key, mask) pairs with grade >= d;
  E(d) = row pairings with shared prefix >= d (pair sightings: what the C++ loop records at level d);
  Etree(d) = E(d) plus each read's own (fwd, rc) row pair, which shares a group but gives no key; U(d) = sum of Etree(e), e >= d;
- the six scores of Section 8 on the sorted grades; s_T = T-th largest score over all keys (stored as float32, compared
  after the same cast); stop level = largest d with at least T keys in D(d) whose T-th score is >= the score of a key with
  every grade d - 1 (the unseen-pair bound of Section 3.2); T = 5n and T = n.

**Result.** All 54 sets: D, K, E, Etree and U agree exactly at every level 14-32; s_T and the stop level agree for every score
and both budgets (54/54 "mismatches: 0"; logs not committed, rerun command in the script header).

**What the audit does not cover.** It shares with batch 45 the sketch binary (`b41/lh_sa`, seed 1) and the definitions above,
so it checks arithmetic and aggregation, not whether the definitions are the right ones or whether the sketches are right.
Truth keys, recall shares, mask concentration and the group composition classes were not recomputed.

**One correction to how Section 8 reads.** U counts unordered row pairs. The C++ loop (`bottom_up_pair_aggregation`,
lexic_hash.cpp L820-858) runs both indices over every member of a group, so at level d it executes sum over groups of |g|^2 =
2 Etree(d) + sum |g| inner iterations, of which E(d) record a sighting (the rest are the reversed order, the diagonal and
read-own-rc pairs). So the current loop's iteration count is about twice U; the U/T figures in Section 8 count sightings and
self pairs, not loop iterations. No conclusion changes; any comparison of operation counts should say which is counted.

## 10. What the large P. falciparum groups are, and where selected positions fall (added 12 Dec, batch 46; measurement only)

*[Corrected and extended by batch 46 README, Addendum 1: offset coherence (not match count) is the new information, and adds modestly beyond match count; composition is an association, not a demonstrated cause; the geometric bound is withdrawn; the alignment criterion is dataset-calibrated with sampled 95% intervals.]*

Full report: `evaluation/results/batch46/README.md`; every cell in `batch46_pf_groups.ipynb`.

**Measured.**
- **Positions.**
  - Selected positions are not stored in the sketch output.
  - They were reconstructed with the sketch-speed selection code, unchanged. The recomputed values equal all 2,000,000 stored values, and the reference first phase agrees on 50,000 cells.
- **Correction to Section 8.** Sketch values hold raw base codes, not mask ranks. Batch 45 decoded them as ranks (0 of 5000 correct), so its low-complexity / repeat-like split is withdrawn. Its overlap-based "genuine" share and all group counts stand.
- **Large groups.** There are 3,126 large groups at level 14 with 660,944 sightings.
  - Alignment evidence counts only for official minimap2 ava-pb chains scoring ≥ 1000. Unfiltered per-pair alignment gives such chains to 81% of truth pairs and 1.7% of random pairs.
  - With that rule, sightings split as follows:

    | category | share of sightings |
    |---|---|
    | expected by composition (14-mer count / order-3 Markov expectation < 3) | 69.1% |
    | unexplained | 16.6% |
    | over-represented, not aligned (≥ 10) | 10.3% |
    | low complexity | 2.5% |
    | recorded overlap | 1.4% |
    | ambiguous | 0.2% |
    | aligned missed overlap or aligned shared repeat | 0 |

  - Groups: 89.8% composition. Under other thresholds composition takes 58-78% of sightings.
- **Masks.** Large-group volume per mask rises with the number of A/T preferred bases among a mask's first 14 positions: median 45-152 sightings at 4-7, 14,644 at 12.
- **True pairs.** For 2,494 truth pairs with a supported chain:
  - 92.3% of the 38,002 matching masks lie inside the overlap in both reads, and 90.7% lie within 500 bp of the chain diagonal;
  - over all masks, a read's selection lies in its overlap at the rate of the overlap's share of the read (0.53 vs 0.56).
- **All large-group keys.** Truth keys match in ≥ 2 masks in 97.4% of cases. Unsupported keys match in exactly one mask in 67-86% of cases, and in ≥ 5 masks in at most 0.14%.
- **Offset coherence.** Among keys with ≥ 2 matching masks, the share on one offset (≥ 80% within 500 bp) is 0.75 for truth keys and 0.06-0.15 for unsupported keys.

**Interpretation.**
- The large groups are mainly strings that composition makes common and that AT-preferring masks rank first. They are not mainly repeats or missed overlaps.
- About a tenth of sightings involve over-represented short motifs.
- Positional information already in the sketches separates true pairs, mainly through the number of matching masks; offset coherence adds to it where a pair matches more than once.
- A coherent diagonal still does not prove an overlap (Winnowmap/minimap2 log, B3).

**Unresolved.**
- A direct test of the composition explanation: sketching reads simulated from the composition model. That is a new experiment and was not run.
- Whether repeat-copy sharing holds, which needs reference coordinates.
- Why the truth file records 12,125 pairs against a uniform-coverage bound of about 4,632.
- How much the threshold on low complexity changes the result.

## 11. Composition null and mask-seed sensitivity (added 12 Dec, batches 47-48)

Reports: `evaluation/results/batch47/README.md`, `evaluation/results/batch48/README.md`. Section B of the LexicHash supplement is
recorded in batch 46 Addendum 2: the 2000 P. falciparum reads are a degree-selected subset (degree ≥ 40 in a minimap2 2.17
overlap graph), not a random genome sample.

**Measured.**
- **Composition null** (order-3 Markov reads, real lengths, seed-1 masks, 3 replicates) against the real reads:

  | | null | real |
  |---|---|---|
  | sightings in large groups | 589k-603k | 661k |
  | median group size | 13 rows | 13 rows |
  | groups with ≥ 100 rows | 1 per replicate | 14 |

  - Per-mask volume correlates with the real reads at Spearman 0.79.
  - 68.5% of the real large groups (79.4% of their sightings) reappear, with the same mask and 14-mer, in at least one null replicate.
  - Of the over-represented groups, 1.3% reappear.
- **Seeds 1-4, batch-46 thresholds unchanged:**
  - sightings vary 2.4-fold (0.66M to 1.57M);
  - composition takes 63-73% of sightings;
  - truth keys: 97% have ≥ 2 matching masks, and 72-75% of those sit on one offset;
  - unsupported keys: 7-11% sit on one offset;
  - adding coherence raises cross-validated AUPRC by 0.007-0.012 overall, and by 0.05-0.09 at 2-9 matching masks.

**Interpretation.**
- Under this null, the composition-mask interaction reproduces the bulk of the large-group workload and most of its mask skew.
- The heaviest groups and the over-represented strings are what the null leaves out.
- The workload depends strongly on the mask draw. The positional signal does not.

**Unresolved.** The tail beyond the null (repeats or local composition; no reference coordinates); one data set; four seeds; the
exact rule behind the truth file.

## 12. Twenty mask seeds and reference coordinates for the tail (added 13 Dec, batches 48 (extended) and 49)

Reports: `evaluation/results/batch48/README.md` (Addendum 2) and `evaluation/results/batch49/README.md`.

**Measured.**

*Twenty seeds* (same reads, truth, code and thresholds):

| | median | range |
|---|---|---|
| large-group sightings | 1.10M | 0.66M-1.57M (10th-90th pct 0.78M-1.34M) |
| groups ≥ 100 rows | 21.5 | 11-37 |
| truth keys on one offset (given ≥ 2 matching masks) | 0.737 | 0.721-0.749 |
| unsupported keys on one offset | 0.089 | 0.061-0.135 |
| coherence gain, AUPRC at 2-9 matching masks | +0.072 | +0.033 to +0.113 |

*Sample and reference:*
- SRR3194822 is P. falciparum 3D7 (BioProject PRJNA313199, BioSample SAMN04516664, PacBio RS II).
- Reads were mapped to GCA_000002765.3 with minimap2 2.31 (map-pb, CIGAR, secondary alignments kept).
- The projection was checked: 93% base agreement, against 33% one base off.

*Tail groups:*
- Of the 14 seed-1 groups with ≥ 100 rows, 12 are dispersed: members at 89-159 different loci, chance identity beyond the shared 14-18 bases, genome-common strings, all present in the null.
- The other 2 sit at read-through junctions.
- Over-represented groups (75): 30 junction artefacts, 32 dispersed, 3 multi-copy, 10 unresolved.
- Junction-artefact groups hold 8.5% of all seed-1 large-group sightings.
- 1,069 of the 2000 reads have an inverted duplicate of one locus. A 14-mer absent from 3D7 sits at the junction in 220 of the 235 motif reads that have one.

**Interpretation.**
- The large-group workload is composition-mask collisions at dispersed loci, plus a library artefact (hairpin read-through in unsplit reads, about half the reads). Multi-copy genomic repeats contribute almost nothing among the examined groups. *[Corrected in Section 13.]*
- The adapter identity of the junction string is recalled, not verified.
- The workload varies with the mask draw. The positional signal does not.

**Unresolved.**
- Seeds other than 1 were not mapped.
- Whether the degree ≥ 40 read selection favoured palindromic reads.
- How the truth file treats palindromic reads beyond its self lines.

## 13. Corrected accounting and the truth file's self lines (added 13 Dec, batch 47 Addendum 2, batch 49 Addendum 1, batch 50)

Reports: `evaluation/results/batch47/README.md` (Addendum 2), `evaluation/results/batch49/README.md` (Addendum 1), `evaluation/results/batch50/README.md`.

**Correction to Section 12.** "Plus a library artefact" overstated the junction share and named an unverified cause.
- Seed 1: 136,199 large-group sightings (20.6%) are in groups that no null forms. Junction groups hold 41.3% of these, composition-labelled groups 35.4%, unexplained 13.7%.
- The term is now "forward/reverse read-through junction" until the junction strings are matched to a published adapter sequence.
- "Multi-copy repeats contribute almost nothing" holds for the 189 placed groups only.

**Measured (batch 50).**
- Truth file self lines: 6,220 lines on 1,342 reads. At θ ≥ 0.2 they give 1,039 (read, strand) keys. For duplicated reads, self-alignment length tracks the duplicated span (Spearman 0.886, median ratio 2.08).
- All 393 truth pairs true on both strands involve a duplicated read (one-strand pairs 54.3%, random 78.3%).
- `lh_eval.py` drops self lines. The authors' `get_gt_df` / `get_overlaps` keeps them, and neither method can predict i = j. Under the authors' code, 22.6% of P. falciparum positives are unreachable (recall ceiling 0.774), assuming their figures used that path (not checked).

- Seeds 5-20 intervals (batch 48 Addendum 3): every 95% lower bound of the coherence gain is above zero over all 20 seeds. At 2-9 matching masks the lowest lower bound is 0.022 (seed 15). Measured on keys with ≥ 2 matching masks; coherence closes about a fifth of the remaining AUPRC gap in both groups (Addendum 4). Algorithmic replicates on one dataset, not biological replicates.

**Unresolved.**
- 265 self-line reads without a detected duplicate.
- **Deferred, not done:** the full-run (unpruned) download. Without it, selection enrichment of duplicated reads is untested.
- Adapter identity.
- How the published figures and the minimap2 baseline were scored.

## Coverage

Fagin et al., the LexicHash paper and supplement, minimap and minimap2 were read as text. Xiao et al., Theobald et al., Gionis
et al. and the MMDS chapter came through a fetch tool's account of their full text, so check exact formulas against the
papers before reuse. Akbarinia et al. (full text blocked), WAND and block-max WAND were not read.
