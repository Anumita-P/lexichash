# MHAP's median-shift estimator under repeats; dynamic graphs with edge deletion

Written 15 Dec 2026. Review questions (b) and (c) of `coordinate_map_and_lsh_log.md` ("Review, 15 Dec 2026"). Question (a),
the padding audit, is in `evaluation/padding_audit/PADDING_AUDIT.md`. Reading only: no analysis batch, experiment, design or
retrieval change. The real-data offset-uncertainty and three-read-chain analysis stays held.

**Convention.** **Code** = read in source code at the place cited. **Established** = stated in a paper read here, with its
section. **Derived** = our argument, given in full. **Ours** = interpretation or extrapolation, not tested. "(not read in full)"
marks a source cited without a full read.

| Source | How it was read |
|---|---|
| MHAP source, [marbl/MHAP](https://github.com/marbl/MHAP) at commit `f21c20a` (master on 15 Dec 2026) | Actual text through the GitHub connector: `sketch/BottomOverlapSketch.java`, `main/MhapMain.java`, `sketch/HashUtils.java` in full; `utils/Utils.quickSelect` signature and comment only; one call site in `impl/MinHashSearch.java` |
| [Holm, de Lichtenberg & Thorup 2001](https://doi.org/10.1145/502090.502095) | Copy in a Princeton course archive, through a fetch tool's account of its text; Sections 1–3 (connectivity) present in full |
| [Henzinger & King 1999](https://doi.org/10.1145/320211.320215) | CORE copy, through a fetch tool's account |
| [Chen & Böhlen 2025](https://doi.org/10.48550/arXiv.2501.02278) | arXiv v2, through a fetch tool's account; its figures were not readable, so no per-operation times are quoted |
| [Iyer, Karger, Rahul & Thorup 2001](https://doi.org/10.1145/945394.945398) (not read in full) | No open copy found; cited only through HDT Sec. 1.4 |
| [Sleator & Tarjan 1983](https://doi.org/10.1016/0022-0000%2883%2990006-5) (not read in full) | Author page refused the fetch; cited only through Henzinger & King Sec. 3.3 |

All DOIs resolve to the papers named; none is retracted (Crossref, 15 Dec 2026).

---

## Part A. MHAP's second stage and its median shift (question b)

### A.1 Formulation (Code)

Defaults (`MhapMain.java`): ordered *k*-mer size 12, ordered sketch size 1,536, `--max-shift` 0.2, `--threshold` 0.78. The 2014
preprint described all 12-mers and a 30% extension (earlier log, Part 2.4); the current code differs on both.

1. **Sketch.** `BottomOverlapSketch(seq, 12, 1536, doRC)`: hash every 12-mer with MurmurHash3, using the **canonical** string
   (lexically smaller of the *k*-mer and its reverse complement) when `doRC` is set (`HashUtils.computeSequenceHashes`).
   Keep the 1,536 smallest hashes with their positions, sorted by hash (a stable radix sort, so equal hashes stay in position
   order). The constructor takes no repeat filter.
2. **Pass 0** (`recordMatchingKmers`, before any median exists): the window is the whole read (initial `medianShift` 0 and
   `absMaxShift` = max length + 1). A merge-join over the two hash-sorted lists records, for each shared hash, the pair of
   **first** occurrences and, if either read holds the hash more than once, also the pair of **last** occurrences — at most
   two records per shared hash. The code comment gives the reason as symmetry under reverse complement.
3. **Median.** `Utils.quickSelect(shifts, count/2)`: the element of rank ⌊count/2⌋, the upper median for even counts. It is
   always one of the observed shifts.
4. **Window.** From the median, the implied overlap length is computed from the read lengths (at least 10), and
   `absMaxShift` = 0.2 × that length.
5. **Pass 1.** The merge-join is repeated, keeping only positions inside the implied overlap (± `absMaxShift`) and shifts
   within ± `absMaxShift` of the pass-0 median. The median and window are then recomputed from the kept records.
6. **`optimizeShifts`.** Among consecutive records with the same position in read 1, keep the one whose shift is closest to the
   median.
7. **Edges and score.** Records within the window give the overlap ends as min/max positions corrected by the uniform-endpoint
   estimator (*n*·min − max)/(*n* − 1); fewer than 3 records means no overlap. The score is a bottom-*k* Jaccard over the 12-mers
   inside those ends, converted to identity; the pair passes at ≥ 0.78 (`MinHashSearch`).

**Not traced.** How a '−' pair reaches this code. MHAP reports processing "fwd and rev" sequences, so a reverse-complement copy
is sketched; with canonical 12-mers, a '+' comparison can also match inverted-repeat 12-mers. Whether that matters in practice
was not checked.

### A.2 How the median behaves (Derived)

Let the recorded shifts be *S*, *n* values; the estimate is *S*₍⌊*n*/2⌋₎ (0-based order statistic).

- **Majority lemma.** If more than *n*/2 values lie in an interval *I*, the estimate lies in *I*. *Proof:* let *c*₋ values lie
  below *I* and *c*₊ above, with *c*₋ + *c*₊ < *n*/2. Then *c*₋ < *n*/2, so *c*₋ ≤ ⌊*n*/2⌋, and *n* − *c*₊ > *n*/2 ≥ ⌊*n*/2⌋;
  the element of rank ⌊*n*/2⌋ therefore lies in *I*. ∎
- **Without a majority, order decides, not size.** The estimate falls in whichever cluster holds the middle rank along the
  shift axis. Clusters at −2,000 (35%), 0 (true, 30%) and +3,000 (35%) give the true shift, although it is the smallest
  cluster. True 40% at the left with repeat clusters of 30% and 30% to its right gives a repeat shift.
- **It never lands in empty space.** Because the estimate is an observed shift, two equal clusters give one of them, not the
  midpoint (unlike a mean, or a two-element median average).
- **Pass 1 cannot recover from a wrong pass-0 median.** It keeps only shifts within ± 0.2 × (implied overlap) of that median, so
  far clusters vanish and the score is computed for the wrong placement. Clusters closer than the window (for example a tandem
  repeat with a period below a fifth of the overlap) stay in, and the re-computed median is again whichever holds the middle
  rank.
- **The per-hash cap limits high-copy *k*-mers, not long repeats.** A 12-mer repeated many times contributes at most two
  records. A long interspersed repeat contributes one record per sampled distinct 12-mer, so its weight grows with its length.
  Roughly (equal sampling density along both reads), a shared repeat of length *R* off the true diagonal outvotes a true overlap
  of length *O* once *R* > *O*.
- **The ends are not robust.** They come from the min and max of the in-window records, so one wrong record inside the window
  moves an end (by at most the window).

### A.3 Established, derived and ours

- **Established (code).** MHAP places the overlap with a two-pass median of position differences, caps each shared hash at two
  records, and applies no repeat filter inside the second stage itself. Its defence against repeats is upstream (frequency
  filter and tf-idf weighting of the MinHash stage, `-f`, `--repeat-weight`) plus the identity threshold.
- **Derived.** The median gives the true placement only when true-overlap records are a majority. Otherwise it follows the
  order of clusters on the shift axis. A wrong first median is locked in by the window.
- **Ours, for LexicHash.**
  - Our coherence takes the median of per-mask offsets on one key. The same lemma applies: the median is the true offset only if
    the true cluster holds more than half of the matching masks. Our multi-cluster offsets have a code-established source
    (tie-breaking picks different copies of an exact repeat on the two strands, `coordinate_map_and_lsh_log.md` 1.3 (iii)),
    and repeat loci are another.
  - MHAP keeps the hit evidence and the placement apart (review finding 5), but its placement still picks one cluster. It does
    not represent ambiguity (several placements) separately from displacement (drift), which review finding 2 requires.
  - MHAP's two-records-per-hash cap has no direct analogue: each LexicHash mask contributes one pick per row, and whether
    repeats attract picks across many masks is untested.

---

## Part B. Dynamic graphs with arbitrary edge deletion (question c)

### B.1 Holm, de Lichtenberg & Thorup 2001 (HDT)

1. **Formulation (Established, Sec. 1, 3).** Fixed vertex set of size *n*, empty start; insert edge, delete edge, query
   "are *u* and *v* connected", interleaved, with no knowledge of the future. Theorem 3: queries O(log *n* / log log *n*)
   worst case; insert and delete O(log² *n*) amortized. Space O(*m* + *n* log *n*) (Sec. 3.2).
2. **Levels and invariants (Established, Sec. 3.1).** Every edge has a level ≤ ℓ_max = ⌊log₂ *n*⌋; *F*_i is the spanning
   forest restricted to edges of level ≥ *i*. Invariant (i): *F* is a maximum spanning forest with respect to level, so a
   non-tree edge's endpoints are connected in the forest of its own level. Invariant (ii): a tree of *F*_i has at most
   ⌊*n*/2^*i*⌋ vertices. New edges enter at level 0.
3. **Deletion (Established, Sec. 3.1).** A non-tree edge is simply removed. A tree edge at level *i* calls Replace(*e*, *i*):
   take the smaller of the two trees of *F*_i (at most ⌊*n*/2^(*i*+1)⌋ vertices), promote its level-*i* tree edges to *i* + 1,
   then scan its level-*i* non-tree edges; an edge that does not reconnect the two sides is promoted, the first that does is
   the replacement. If none is found, recurse at level *i* − 1; at level 0 there is no replacement.
4. **Cost argument (Established).** Each scanned non-replacement edge pays for its own promotion; levels only increase and are
   bounded by log *n*, so each edge is charged O(log *n*) promotions of O(log *n*) each. Each *F*_i is kept in Euler-tour
   trees (Sec. 2.1) whose nodes store size and flags for incident level-*i* tree and non-tree edges, so link, cut, query and
   flag updates are O(log *n*).
5. **Contradictory or noisy constraints.** None: edges are unlabelled; the structure answers connectivity only.
6. **Transfers / needs adaptation (Ours).** Transfers: keeping redundant edges as non-tree edges and finding a replacement when a
   tree edge goes is exactly "keep redundant evidence, delete arbitrary edges" (review finding 4). Needs adaptation: labels.
   Connectivity says nothing about whether the relations along a path are consistent; see B.5.

### B.2 Henzinger & King 1999

1. **Formulation (Established, Sec. 2).** The first polylogarithmic fully dynamic connectivity: Las Vegas, amortized expected
   O(log³ *n*) per update, O(log *n* / log log *n*) per query (abstract, Sec. 1.2). Same level idea; after a tree-edge deletion it
   **samples** about *c* log² *n* non-tree edges incident to the smaller side to find a replacement, gathering all of them only
   when sampling fails (Sec. 2.1.2).
2. **Euler-tour trees (Established, Sec. 2.1.4–2.1.5).** A spanning tree is stored as its Euler tour in a balanced search tree;
   link, cut and rerooting are interval splices, O(log *n*). Nodes carry counts of non-tree edges and occurrences. This is the
   structure HDT builds on.
3. **Assumptions (Established).** Undirected graph; operation sequences of length Ω(*m*₀). The adversary model is not stated
   on the copy read (flag: check before relying on expected bounds under adaptive updates).
4. **Contradictory constraints: bipartiteness (Established, Sec. 3.3).** Reduced to a two-weight minimum spanning forest. The
   spanning forest is also kept as a Sleator–Tarjan dynamic tree, used on insertion to decide whether a non-tree edge closes an
   even or an odd cycle. Tree and "even" edges weigh 0, "odd" edges 1; the graph is bipartite iff no weight-1 edge remains.
   On a tree-edge deletion an even replacement is preferred. "An even edge never becomes odd", so each edge changes weight at
   most once.
5. **Transfers (Ours).** Our strand relation is a parity (Z₂) label: '+' even, '−' odd along a cycle of reads. The bipartiteness
   machinery is a published precedent for maintaining Z₂ consistency under arbitrary insertions and deletions.
6. **Needs adaptation (Ours).** Offsets are not parities; see B.5.

### B.3 Chen & Böhlen 2025: measured costs

- **Established (Sec. 3–5, Table 3–4, Fig. 17–23).** Ten structures (HDT, Henzinger–King and a sampling variant, link-cut trees,
  D-trees, local trees and others), all implemented in Python, on synthetic and real graphs up to billions of edges, with
  random-edge deletion workloads. HDT-style level structures carry a *c*·|*V*|·log |*V*| space term and use more memory than
  D-trees and spanning-tree variants; link-cut trees have no replacement search, so their deletions can traverse whole trees.
  Their recommendation: partitioned level structures are expensive to build and maintain.
- **Limit.** Python implementations; the per-operation times are in figures that were not readable. Constants do not transfer.

### B.4 Not read in full

Iyer et al. 2001 (experimental study of HDT; HDT Sec. 1.4 says variants "performed very well"); Sleator & Tarjan 1983 (link/cut
trees, O(log *n*) per operation, path aggregates); top trees (Alstrup et al. 2005). Any use of path aggregates would need these
read first.

### B.5 What this means for LexicHash (Derived arithmetic; Ours interpretation)

- **Scale.** The *P. falciparum* evaluation set has *n* = 2,000 reads, 133,814 keys with ≥ 2 matching masks and 584,914 keys in
  large groups (`evaluation/results/batch46/README.md`, lines 116 and 247). log₂ *n* ≈ 11, so HDT's O(log² *n*) amortized update
  is about 121 × a constant, each edge is promoted at most 11 times, and space is O(*m* + *n* log *n*). Rebuilding a union–find
  from scratch costs O(*m* α(*n*)), about 6 × 10⁵ steps here. Ignoring constants, a dynamic structure pays only if there are more
  than about *m* / log² *n* ≈ 5 × 10³ deletions between rebuilds. At this scale, recomputation is cheap; dynamic structures
  matter only for whole runs (10⁵–10⁶ reads) with interleaved deletions and queries.
- **Connectivity is not consistency (Derived).**
  - For **exact** group labels, consistency of a cycle does not depend on which spanning tree is held: the composed label around
    a cycle is a property of the cycle. That is why Henzinger–King can promise "an even edge never becomes odd". Strand labels
    are exact Z₂ labels, so this carries over to strand alone.
  - **Offsets are noisy.** "Consistent within tolerance" is not transitive. The label of a non-tree edge is checked against the
    label composed along the tree path, which adds the noise of every tree edge on that path. Whether an edge is consistent
    therefore depends on which spanning tree is held, and a replacement after a deletion can change the verdict for other
    edges. The monotonicity argument fails.
  - **This is where false precision would accumulate:** in path composition, not in the edges themselves. It answers the
    review's constraint that offset uncertainty must be represented "without silently accumulating false precision": a
    dynamic structure would have to carry uncertainty along paths, which none of the papers read here does.
- **Nothing here supplies a rule for what to delete.** All structures assume deletions are given.

## Summary for review (no proposals)

1. **MHAP's median.** Correct placement only with a true-overlap majority among sampled 12-mer matches; otherwise the cluster
   holding the middle rank wins, and pass 1 locks it in. Repeats are fought upstream, not in the median. The same lemma bounds
   our median-offset coherence.
2. **Edge deletion.** HDT gives deterministic amortized O(log² *n*) connectivity with arbitrary deletions by keeping redundant
   edges and promoting them; Henzinger–King's bipartiteness shows exact Z₂ consistency (our strand) can be maintained the same
   way. Noisy offsets break the argument because consistency becomes path-dependent.
3. **Scale.** For the 2,000-read set, recomputation is cheaper than any dynamic structure unless there are thousands of deletions
   between queries.

Still held: the real-data offset-uncertainty and three-read-chain analysis; any retrieval algorithm.
