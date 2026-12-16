# Reading log: repeat-aware candidate retrieval under a global budget (from 16 Dec 2026)

Plan: `literature/PLAN_reading_repeat_aware_retrieval.md` (approved with Amendments R1–R5).

**Tags.**
- **[text]**: read from the paper's own text, whether a PubMed Central full text through the PubMed connector or a PDF.
- **[account]**: a fetch tool's account of a full-text page.
- **[code]**: read from the authors' code.
- **Derived**: our argument, given in full.
- **Ours**: interpretation, not tested.

"(not read in full)" marks a paper cited without a full read. No designs and no experiments in this log.

## 1. Spectral Jaccard Similarity (Baharav, Kamath, Tse, Shomorony 2020)

[Baharav et al. 2020](https://doi.org/10.1016/j.patter.2020.100081), *Patterns* 1:100081.

**How it was read.** Main text [text], whole, from PubMed Central PMC7660437 through the PubMed connector. The supplement was not read:
- the supplement PDF (`mmc1.pdf`: Appendices A–E, Figures S1–S11, Table S1) was refused twice by the fetch service's rate limit;
- the main-text figures were not visible, so no per-data-set AUC is quoted.

What the appendices would give on computation was taken from the authors' code [code]: `TavorB/spectral_jaccard_similarity`,
commit `b8305f3`, the copy already used for the NCTC benchmark. The earlier seed-paper notes (7 Dec) agree with what is below.

### 1.1 Formulation [text]
- **Collision matrix and model.** For a reference read *S*₀ and every other read *S*ᵢ, *i* = 1…*n*, and *H* hash functions on k-mers
  (*k* = 7), the min-hash collision matrix is A₀[*i*, *j*] = 1{h_j(Γ(S₀)) = h_j(Γ(Sᵢ))} (Eq. 8). It is modelled as Ber(*pᵢ*) ∨ Ber(*q_j*):
  - *pᵢ* is the pair's alignment term, *p* = α / (2 − α) for an overlap of fraction α (Eqs 2, 6);
  - *q_j* is a per-hash "unreliability", the chance of a spurious collision from common k-mers (Eq. 7).
- **Rank one after an offset.** E[A₀] − 11ᵀ = (1 − *p*)(*q* − 1)ᵀ (Eq. 9). So the leading left singular vector of A₀ − 11ᵀ is
  proportional to 1 − *p*, and *p* is the SJS; the leading right singular vector is proportional to *q* − 1.
- **Per reference read, not one global matrix.** The paper computes the decomposition separately for each reference read. Its stated
  reason (Appendix C, not read) is that a hash's discriminative power depends on which k-mers the reference read contains.
- **Normalisation** [code, `runSVDexperiments_pipelined.py`].
  - A few synthetic reads (default 5) are appended to the matrix as calibration rows. Each is drawn i.i.d. from the data set's
    empirical 7-mer distribution (`generateRandReads.py`).
  - Then *pᵢ* = 1 − |*uᵢ*| / |median(*u* over the synthetic reads)|, and *q_j* = 1 − |*v_j*| / max|*v*|.
  - The p values are therefore scaled against what a read with no true overlap scores under the data's own k-mer frequencies.
- **Approximate SJS (aSJS)** [text, Eqs 11–12].
  - When most pairs do not overlap, the column mean q̄_j, the share of reads that collide with S₀ on hash *j*, approximates *q_j*.
  - One power-iteration step then gives *pᵢ* ∝̃ (1/H) Σ_j A_ij (1 − q̄_j).
  - This is Jaccard estimation in which each hash's collision is down-weighted by how many other reads collide with the
    reference on that hash.
  - In the code, `x = (A − 11ᵀ)(1 − colsum / max colsum)`, rescaled to [0, 1] [code, `generateAUCs_pipelined.py`].

### 1.2 Answers to the five questions (R2)
1. **The spectral representation.** A rank-one factorisation of the reference's collision matrix after the offset. Each score row is
   explained as pair signal "or" hash noise; the estimator becomes a weighted Jaccard whose per-hash weights are learned from
   the reference's collision pattern [text].
2. **High-frequency k-mers and repeats.**
   - The effect is handled through the **hash, not the k-mer**. A hash whose minimum falls on a common k-mer makes many reads
     collide with the reference, so its *q_j* is large and its collisions count less.
   - Figure 10 (not visible; described in the text) relates *q_j* to the collision probability of the hash's argmin k-mer, on
     *E. coli* and NCTC5047 [text].
   - Repeats enter only as "common k-mers". The paper allows that α may include repeat matches as well as the overlap, but
     models overlaps only ("a sufficiently good model") [text].
3. **Candidate generation or similarity estimation?** **Similarity estimation only.**
   - Every reference read is compared with every other read: O(n²H) collisions, plus an SVD per reference read, or one
     matrix–vector product for aSJS [text]. The code builds the full matrix of each reference against all *n* reads [code].
   - The paper names ways to save comparisons, adaptive Monte Carlo and bottom sketches, without testing them [text].
   - **So SJS does not address a candidate budget**: it re-scores pairs that have already been compared.
4. **Assumptions behind the robustness** [text, plus Derived].
   - The noise term depends on the hash (*q_j*), not on the pair, so it is shared by all target reads of one reference.
   - Collisions are independent across hashes.
   - Noise only adds collisions (the "or").
   - aSJS also needs most pairs not to overlap (p̄ ≈ 0).
   - **Derived:** a spurious collision specific to one pair is not hash-level noise and is not removed. An example is two reads
     that share one repeat copy that the other reads lack: it lands in *pᵢ*. The model fits repeat-induced matches only when
     the repeated sequence is common across the data set, as GC bias or high-copy repeats are.
   - Appendix A's generative model was not read.
5. **What drives the improvement** [text].
   - The comparisons reported:
     - SJS against exact Jaccard (higher ROC AUC on all 40 NCTC sets at θ = 0.3, with DALIGNER and with minimap2 truth;
       R² of score against alignment size 0.18 → 0.48 on *E. coli*);
     - aSJS against SJS ("nearly as well", Figures S4 and S9, not seen);
     - per-reference against global *q* (Appendix C, not read);
     - number of hashes (about 150 hashes of SJS beat exact Jaccard).
   - The gain grows with the data set's mean collision probability, i.e. with k-mer skew (Figure 8).
   - **No ablation separates the weighting from the normalisation by synthetic reads**, and aSJS shows that one power step, a
     frequency down-weighting, carries most of it.

### 1.3 Template items
- **Evidence beyond one shared seed:** none positional. Only *how often the colliding hash value occurs among the other reads*,
  per reference read.
- **Cost:**
  - SJS: O(nLH) to hash, O(n²H) collisions, *n* SVDs (power iteration Õ(nH) each).
  - aSJS: O(n²H) in all.
  - Timings on *E. coli* (*n* = 1,000, *H* = 1,000, one core): SJS 1,352.9 s, aSJS 10.88 s, min-hash Jaccard 4.47 s [text].
  - Per reference read over all pairs, not under a global budget.
- **Evidence:**
  - three PacBio sets (*E. coli* K-12, NCTC4163 the most skewed, NCTC4174 the least) plus 40 NCTC sets, about 1,000 reads each;
  - truth from DALIGNER, minimap2 as a check; θ = 0.3, and 0.8 on *E. coli*; k = 7.
  - The authors note that DALIGNER's own Jaccard-like filter biases that truth towards Jaccard [text].
- **Against the four requirements:**
  - new information: a frequency signal, yes;
  - efficiency under T = αn: not shown, all pairs;
  - repeat robustness: for genome-wide common k-mers, not for pair-specific repeats;
  - independent validation: AUC on held-out truth, but on all pairs, not on retrieved candidates.

### 1.4 For LexicHash (R3 classes)
- **Direct transfer:** aSJS weights applied to LexicHash's per-mask match indicators (or match lengths) after retrieval. This
  re-scores the retrieved pool and cannot by itself recover the false-pair budget.
- **Engineering adaptation, Ours.**
  - The quantity aSJS uses, how many reads share the reference's value on a hash, has a direct LexicHash counterpart: the number
    of reads in the prefix-tree node at the matched depth for that mask.
  - That count is available during the bottom-up pair collection, before the budget is spent, and it was **not** among the
    signals tested by C3 (offset clusters, majority, padding).
  - Group sizes were measured before, but only as retrieval workload (batches 45–48, *P. falciparum*, groups at level 14),
    not as a signal separating false from true pool pairs.
  - Using it to order or exclude pairs at collection time is still an adaptation of SJS's idea. Whether it separates false pairs
    is untested.
- **Novelty boundary.** A LexicHash variant that down-weights frequent matches is SJS's idea transplanted, and shares an author.
  It would be new only if:
  - (a) the weighting acted inside retrieval under the budget, which SJS does not attempt, with a stated reason why it should
    preserve true pairs; or
  - (b) it handled pair-specific repeats, which SJS's hash-level model by construction cannot.

## 2. DALIGNER (Myers 2014)

[Myers 2014](https://doi.org/10.1007/978-3-662-44753-6_5), WABI 2014, LNCS 8701:52–67.

**How it was read.** [account] of the author's copy, `publications.mpi-cbg.de/Myers_2014_6106.pdf`, the whole paper. The PDF text
loses ε, subscripts and some table columns, so formulas below are in standard notation, and values that the account flagged as
uncertain are not used. The publisher's copy is paywalled, and OpenAlex lists no open copy.

### 2.1 Formulation [account]
- **Hit lists.** Each read block gives a list of (k-mer, read, position), packed into 64-bit integers and sorted with a threaded
  LSD radix sort. A merge of two sorted block lists gives every pair hit (a, b, i, j) with equal k-mers, sorted by (a, b, i), so
  each read pair's hits are contiguous.
- **Diagonal bands.**
  - Each hit falls into band d = ⌊(i − j)/2s⌋ and also into band d + 1, so neighbouring diagonals overlap.
  - Count(a, b, d) is the number of bases of read *a* covered by the union of the k-mers in bands d and d + 1. It counts **bases,
    not k-mers**, so that three overlapping hits (k + 2 bases) and three disjoint hits (3k bases) are weighed by their probability.
  - A band is a hit when Count ≥ h. The preferred setting is (k, h, s) = (14, 35, 6).
  - Every hit position in a qualifying band seeds the extension, unless it already lies inside an alignment found from an earlier
    seed.
- **Extension.** An O(nd)-style wave from the seed in both directions, pruning points with too few matches in the last C = 60
  columns or too far behind the leading anti-diagonal. It is heuristic, with a claimed failure rate below one per 10⁹ bases and no
  proof.

### 2.2 Repeats, frequency and assumptions [account]
- The analysis assumes independent uniform errors, near-Poisson sampling, equal base frequencies and independent k-mer hits.
  Under it a conserved k-mer has probability π = (1 − 2ε)^k. Example: k = 14, ε = 15%, τ = 1,500 bp gives about 10 expected hits,
  and only 0.26% of true pairs have two hits or fewer.
- **Repeats are not modelled.**
  - A k-mer occurring c times generates on the order of c² pairs, and the paper names repeats as the main cost driver.
  - Frequent k-mers are suppressed by a hard cutoff where needed: on *E. coli* the run "had to" suppress overly frequent k-mers
    and soft-mask low-complexity intervals; on human, k-mers occurring more than 20 times were removed. The 40× synthetic test
    used no suppression.
  - No general cutoff rule is given.

### 2.3 Template items
- **Evidence beyond one shared seed:** offset consistency. Many hits on one diagonal band, counted as covered bases, are needed
  before any alignment. This is the closest published analogue of LexicHash's offset clusters across masks.
- **Cost** [account]:
  - O(N) to build the lists and O(L log L) to sort them;
  - O(N²/Σ^k) random hits, plus about Nc/π² from correlated pairs;
  - repeats make the cost quadratic in k-mer occurrence counts.
  - The filter is all-pairs within a block, under no budget. Its cost is controlled only by k and by suppressing frequent k-mers.
- **Evidence** [account]:
  - Synthetic 10 Mb genome, 40×, 10 kb reads, ε = 15%, overlaps ≥ 1 kb: at (14, 35, 6) it misses 0.020% of overlaps, with
    7.02% false discoveries; the filter takes 132 s of 995 s.
  - Against BLASR: sensitivity 97.3–98.7% against 85–87%, at 22–39 times the speed.
  - *E. coli*: 31,700 reads, 1.44 million overlaps in 1,256 s.
  - The synthetic genome is random, so it has no repeats; the specificity figure says nothing about repeat-induced pairs.
- **Against the four requirements:**
  - new information: diagonal consistency;
  - efficiency under a budget: no;
  - repeat robustness: only by hard frequency suppression;
  - independent validation: synthetic and BLASR-relative only.

### 2.4 For LexicHash (R3 classes)
- **Derived: diagonal consistency separates chance matches, not shared repeats.**
  - Two reads that both contain one copy of a 3 kb repeat share many hits on **one** diagonal over that 3 kb, so they pass
    DALIGNER's band test as strongly as a true 3 kb overlap.
  - What separates them is geometry. A true overlap's consistent diagonal runs to an end of each read (a dovetail or containment);
    a shared repeat's stops inside both reads.
  - DALIGNER leaves that decision to later stages. The minimap/miniasm overhang rule makes the same distinction after mapping
    ([Li 2016](https://doi.org/10.1093/bioinformatics/btw152), read earlier).
- **Direct transfer / engineering adaptation.** Counting agreeing evidence on one offset is what LexicHash's offset clusters and the
  project's earlier coherence scoring already do, so a band-count score adds nothing new.
- **Ours: a geometric quantity LexicHash can compute but does not use.**
  - Each mask match gives positions (x_lo, x_hi), and the offset implies the overlap interval.
  - From these LexicHash can tell whether the agreeing matches *spread across* the implied overlap and reach the read ends, or
    *concentrate* in a sub-interval.
  - This is not one of the C3 flags, and whether it separates false pairs is untested.
  - **Against MHAP** (checked in `mhap_median_and_dynamic_connectivity_log.md` A.1).
    - MHAP's second stage already estimates the overlap's ends from the in-window matched positions, using a uniform-endpoint
      correction of min and max, and then scores identity only inside those ends.
    - Per the traced code it does **not** compare those ends with the overlap implied by the median offset and the read lengths.
      A shared repeat would therefore give ends at the repeat's limits and a high identity inside them.
    - So the "spread across the implied overlap" quantity is adjacent to MHAP's, not taken from it. Applied after retrieval it
      would be an engineering adaptation; it becomes a candidate only if it acts inside the budget.
- **Novelty boundary.** Diagonal banding itself is DALIGNER's. A LexicHash contribution would have to use consistency **inside
  retrieval under the budget**, with positions available from the sketch, and separate shared repeats from overlaps, which band
  counts by themselves cannot.

## 3. MECAT (Xiao et al. 2016 preprint; 2017 *Nature Methods*)

Preprint [Xiao et al. 2016](https://doi.org/10.1101/089250) v1; published version [Xiao et al. 2017](https://doi.org/10.1038/nmeth.4432)
(not read in full).

**How it was read.**
- [account] of the bioRxiv v1 full text (HTML) and of its PDF. In both, every equation (the expected number of matched k-mers and
  the DDF itself) is an image, Tables 1–2 have no values, and Supplementary Note 2 (parameters) is absent.
- The DDF and all parameters below therefore come from the authors' code [code]: `xiaochuanle/MECAT` (GitHub, commit `db0a7e9`, 2019-02-26,
  default branch), `src/mecat2pw/pw_impl.cpp`, `pw_impl.h`, `pw_options.cpp`.
- The *Nature Methods* version is paywalled and was not read.

### 3.1 Formulation [code unless marked]
- **Index and seeds.**
  - Target reads are indexed by every 13-mer (`kmer_size = 13`) and split into segments of `ZV` = 2,000 bp.
  - Query 13-mers are taken every `BC` = 10 bp (the paper's step *sl*).
  - For each segment, a query 13-mer contributes at most one record (`seednum < km + 1`), so a k-mer repeated within one
    segment counts once. The paper describes this as excluding k-mers matched more than once within a block [account].
  - At most `SM` = 40 records are kept per segment.
- **Distance difference factor (DDF).** For two matches *i*, *j* with query seed indices *s* (query position *s*·BC) and target
  positions *t*, they support each other when both differences are positive and
  |(t_j − t_i) / ((s_j − s_i) · BC) − 1| < `ddfs_cutoff`.
  - The cutoff is **0.25** in the code (PacBio and Nanopore), against ε = 0.3 in the preprint [account].
  - In words: the distance between the two matches in the target must equal their distance in the query within 25%. This is a
    **relative** offset-consistency test, not a fixed band.
- **Scoring** (`find_location`).
  - Mutual scoring: every pair of matches in a segment pair that passes the DDF test adds one point to each match. The
    highest-scoring match is the seed, with ties broken randomly [account].
  - Extension: matches in neighbouring segments add points when they pass the DDF test against the seed. A neighbouring segment
    with 80% of its matches passing is marked and skipped [account].
  - A candidate is kept only if its score is at least 2·`min_kmer_match` + 2.
- **Per-read budget.** The top `num_candidates` = 100 candidates per query read go on to gapped extension (`-n`, default 100).

### 3.2 Repeats and frequency
- Repeated k-mers are handled only **within a segment**, by counting one record per query k-mer, plus the 40-record cap.
- The paper sets **no global frequency cutoff**, and argues that masking low-complexity sequence or ignoring repetitive k-mers
  can lose true overlaps [account].
- **Derived:** like DALIGNER's bands, the DDF test admits a shared repeat copy. Matches inside a common repeat keep their mutual
  distances, so they score as consistently as a true overlap of the same length. The ranking against other candidates of the same
  read is what keeps the budget, not repeat detection.

### 3.3 Template items
- **Evidence beyond one shared seed:** relative positional consistency (distance ratios) between pairs of matches, accumulated
  from a seed across neighbouring segments.
- **Cost:** O(N²) mutual scoring within one segment pair and O(N) extension, for N matches. The authors call the whole
  "pseudo-linear" [account]. Memory is about a quarter of the read data (2-bit encoding).
- **Evidence** [account]:
  - Simulated *E. coli* 20×, yeast 20× and human chr1 5× with known positions. DALIGNER has the highest sensitivity but the
    lowest precision (9.1% on human chr1); BLASR and MHAP have high precision and low sensitivity; MECAT is high on both but
    below DALIGNER in sensitivity.
  - Speed: on human, 7 times faster than MHAP-fast and 15 times faster than DALIGNER.
  - No per-table numbers were readable.
- **Against the four requirements:**
  - new information: relative positional consistency;
  - efficiency: a **per-read** top-100 budget, not a global one;
  - repeat robustness: within-segment de-duplication only;
  - independent validation: simulated truth, with precision reported.

### 3.4 For LexicHash (R3 classes)
- **Direct transfer.** DDF scoring needs many matched k-mers per pair with their positions. LexicHash has one pick per mask per
  read, so a pair's matches number at most the masks that match it. A DDF-style mutual score over those matches is close to
  what offset clustering already computes: an engineering variant (relative instead of absolute tolerance), not new.
- **Ours.**
  - MECAT's per-read top-*k* budget is a different allocation from LexicHash's global top-αn.
  - The NCTC finding that false pairs crowd the global pool (Stage 2) raises a question: does a per-read cap redistribute the
    budget away from reads whose matches are dominated by repeats? That is an allocation question, not a new signal.
  - Per-read top-*k* is MECAT's (and minimap2's, via its chain cap); applying it to LexicHash would be transfer.
- **Novelty boundary.** Relative-distance consistency and per-read top-*k* are both in MECAT. Neither separates a shared repeat
  from an overlap.

## 4. BELLA (Guidi, Ellis, Rokhsar, Yelick, Buluç 2021)

[Guidi et al. 2021](https://doi.org/10.1137/1.9781611976830.12), SIAM ACDA21; preprint [Guidi et al. 2018](https://doi.org/10.1101/464420).

**How it was read.** [account] of the published ACDA21 version from the last author's page
(`people.eecs.berkeley.edu/~aydin/bellasiamacda2021.pdf`), the whole paper.
- Text extraction garbled symbols. The probability threshold behind *l* and *u*, the threshold *n* and the exponent of Eq. 4.10
  were not readable with certainty, and they are not quoted as exact.
- The bioRxiv PDF that OpenAlex lists returned a client error.

### 4.1 Formulation [account]
- **Reliable k-mers (Sec. 4.2).** A k-mer from a unique genomic region is observed intact *m* times at depth *d* with binomial
  probability C(d, m)·(1 − e)^{km}·(1 − (1 − e)^k)^{d−m} (Eq. 4.3).
  - The lower bound *l* is the smallest *m* at which the cumulative probability from *m* = 2 exceeds a user threshold. The upper
    bound *u* is found the same way, summing down from *m* = *d*.
  - K-mers with multiplicity outside [*l*, *u*] are discarded globally.
- **Candidates by SpGEMM (Sec. 4.3).**
  - *A* is a reads × reliable-k-mers matrix whose nonzeros hold positions. *AAᵀ* (lower triangle, batched) gives the candidate
    pairs.
  - A custom semiring stores, per pair, the count of shared k-mers and the positions of up to two of them. The overlap matrix is
    over 99% sparse.
- **Binning.**
  - Each shared k-mer gives an overlap-length and orientation estimate. Estimates within β = 500 bp share a bin.
  - Only the two bins with the most votes are kept, each with a representative k-mer, as the seeds for alignment.
- **Adaptive threshold (Sec. 4.4).**
  - The expected alignment score per base is ϕ = αp² − β(1 − p²), i.e. 2p² − 1 for α = β = 1. Pairs are kept above (1 − δ)ϕ·L,
    with δ from a multiplicative Chernoff bound.
  - For L = 2,000 and δ = 0.1 the stated tail probability is ≤ 5.30 × 10⁻⁷.
  - Extension uses x-drop with x = 50.

### 4.2 Repeats and frequency [account]
- **Repeats are handled at the k-mer level, globally, by the upper bound *u*.**
- The paper argues that discarding repeat k-mers loses little:
  - if a read is longer than the repeat, its non-repetitive sequence still supports the true overlap;
  - if it is shorter, the overlap is ambiguous and uninformative.
- No measured effect of *u* on recall or precision is reported.
- Syncmer sampling leaves the reliable range unchanged; minimizer sampling is left as future work.
- **Derived, with our measurements.**
  - The argument needs reads longer than the repeats. Our NCTC assemblies have longest exact repeats of 1.5–13.3 kb, against
    read lengths of about 10 kb, and *P. falciparum* 23.7 kb (Stage 1 strata).
  - So in some NCTC sets and in *P. falciparum* the premise fails for the longest repeats. There, a pair sharing only a repeat
    has, after filtering, either nothing in common or, for repeat k-mers that stay under *u*, a repeat-induced candidate.
  - The *u* bound removes only k-mers whose copy number pushes their multiplicity above the depth model. A two-copy repeat at depth
    d has expected multiplicity about 2d(1 − e)^k, which can fall inside [*l*, *u*] when the threshold is loose.

### 4.3 Template items
- **Evidence beyond one shared seed:** a count of shared reliable k-mers, plus agreement of their implied overlap lengths
  (binning at 500 bp). Consistency is used to choose the seed, not to reject the pair.
- **Cost:** no formal bound. Column-wise SpGEMM is faster than all-pairs when *AAᵀ* is sparse. Runtime on *C. elegans* 40×:
  9,042 s against DALIGNER's 22,798 s.
- **Evidence:**
  - simulated (PBSIM, 15% error): *P. aeruginosa*, *V. vulnificus* and *A. baumannii* at 30×, *C. elegans* 20×, with simulator
    truth;
  - real: *E. coli* 30×/100×, *E. coli* CCS 29×/290×, *C. elegans* 40×, with truth from minimap2 mapping;
  - a true pair needs ≥ 2 kb of shared reference.
  - F1 against minimap2: 89.9–93.5 vs 88.8–93.7 on synthetic data; on real data 84.2 vs 83.2 (*E. coli* sample), 68.0 vs 70.3
    (*E. coli* 100×), 98.7 vs 81.9 (CCS), 74.6 vs 50.0 (*C. elegans* 40×). MHAP precision on *C. elegans* 20× is 6.41%.
- **Against the four requirements:**
  - new information: global k-mer multiplicity against a depth model;
  - efficiency: no fixed budget (all candidates from *AAᵀ*, then aligned);
  - repeat robustness: by removing high-multiplicity k-mers, valid only when reads are longer than the repeats;
  - independent validation: simulated and mapping truth, F1 reported.

### 4.4 For LexicHash (R3 classes)
- **Engineering adaptation.**
  - BELLA's bound is for a fixed *k*. In LexicHash a match is a shared prefix of variable length *y* (14–32) under one mask, and
    the number of reads sharing it is the size of the prefix-tree node at depth *y*.
  - A "reliable match" rule would compare that node size with the depth model's expected multiplicity for a unique region at
    length *y*, about *d*(1 − e)^y per strand.
  - Deriving the bound per length is new arithmetic, but the idea is BELLA's. The same node size is the quantity noted under
    SJS (§1.4), which weights it softly where BELLA cuts it hard.
- **Direct transfer:** BELLA's top-two binning per pair is close to LexicHash's offset clusters (500 bp gap, the same β), so it
  adds nothing.
- **Novelty boundary.** Frequency-based exclusion of repeat seeds, by threshold (BELLA, DALIGNER, minimap2) or weight (SJS,
  Winnowmap, MHAP), is well covered. A LexicHash variant would be new only if it used frequency **during** the budgeted collection,
  for example to stop expanding over-full nodes, with a guarantee about the true pairs it keeps. BELLA's guarantee is
  probabilistic per k-mer and assumes reads longer than repeats, which our data violate for the longest repeats.

## 5. Order Min Hash (Marçais, DeBlasio, Pandey, Kingsford 2019)

[Marçais et al. 2019](https://doi.org/10.1093/bioinformatics/btz354), *Bioinformatics* 35(14):i127–i135 (ISMB).

**How it was read.** [text], the whole paper, from PubMed Central PMC6612865 through the PubMed connector. Supplementary Figure S1
(repeated phylogenies) was not read; nothing below depends on it.

### 5.1 Formulation [text]
- **Uniquified k-mers.** Each k-mer of *S* is paired with its occurrence number (how many earlier copies of it lie to its left),
  giving the multiset M_k^w(S).
- **The sketch.** For a permutation π of these pairs, h^w_{ℓ,π}(S) is the ℓ smallest pairs under π, **listed in their order
  along S**; h_{ℓ,π}(S) keeps only the k-mers.
  - With ℓ = 1 it is an LSH for the weighted Jaccard: Pr[collision] = J^w (Theorem 1).
  - For 2 ≤ ℓ ≤ n − k it is a gapped LSH for the edit similarity (Theorem 2), with bounds p¹ (Eq. 6) and p² (Eq. 9). The upper
    bound rests on the longest common subsequence of shared k-mers and on a count of increasing subsequences via patience sorting
    (Lemma 3).
- **Practical sketch.** *m* vectors of ℓ k-mers plus an order vector, size O(kmℓ). Canonical k-mers are incompatible with the
  order information, so forward and reverse sketches are both stored, and each comparison is done twice.
- **Recommended** 2 ≤ ℓ ≤ 5. A larger ℓ needs at least ℓ + k − 1 aligned bases and more vectors to keep the variance low.

### 5.2 Repeats and frequency [text]
- Occurrence numbers handle repeated k-mers **within a sequence**, so that copies keep their relative order. Weighted Jaccard
  then penalises differing multiplicities (the 0…01…1 example).
- There is **no treatment of k-mers that recur across the data set** (genome-wide repeats), and no candidate-retrieval experiment.
- The motivating failure is k-mer content without order: de Bruijn sequences, and IS-element insertions in *E. coli* that keep
  k-mer content almost unchanged. OMH recovers the simulated insertion phylogeny where weighted Jaccard does not (m = 10,000,
  k = 22, ℓ = 3; mostly also at m = 100 to 1,000).

### 5.3 Template items
- **Evidence beyond one shared seed:** the relative order of ℓ sampled k-mers.
- **Cost:** a sketch of O(kmℓ) and two comparisons per pair. There is no index or retrieval structure, and no budget.
- **Evidence:**
  - theory (gapped-LSH bounds);
  - 10⁶ random binary pairs of length 100 (OMH tracks edit dissimilarity better than Jaccard);
  - simulated *E. coli* IS insertions (phylogeny).
  - No sequencing reads and no overlap detection.
- **Against the four requirements:**
  - new information: order;
  - efficiency under a budget: not addressed;
  - repeat robustness: within-sequence copies only;
  - independent validation: synthetic only.

### 5.4 For LexicHash (R3 classes)
- **Derived: order does not separate a contiguous shared repeat from an overlap.**
  - OMH's guarantees concern **global** edit similarity of two sequences of length *n*; a read overlap is a local, suffix–prefix
    relation.
  - Inside a shared repeat copy the k-mers are in the same order in both reads, exactly as in a true overlap. An ℓ-tuple collision
    there is about as likely as ℓ independent min-hash collisions inside the repeat.
  - Order helps against rearranged or shuffled shared content, which is not the failure Stage 2 measured.
- **Direct transfer.**
  - For LexicHash, the order of matched picks across masks is already implied by offset consistency. A forward-strand pair with
    equal offsets has its picks in the same order in both reads, so it is a stronger condition than OMH's.
  - Tying ℓ masks into one key is the AND-amplification already covered in the LSH reading
    (`coordinate_map_and_lsh_log.md` 2.2–2.3).
- **Novelty boundary.** OMH adds no information that LexicHash's positions and offsets do not already give. Its theory does not
  carry over to local overlaps without a new argument.

## 6. mapquik (Ekim, Sahlin, Medvedev, Berger, Chikhi 2023)

[Ekim et al. 2023](https://doi.org/10.1101/gr.277679.123), *Genome Research* 33(7):1188–1197.

**How it was read.** [text], the whole main text, from PubMed Central PMC10538364 through the PubMed connector.
- Tables 1–2 are images and were not visible; the numbers below are from the text.
- The supplement (parameter study, Algorithms 2–4, identity sweep Figure S1) was not read.

### 6.1 Formulation [text]
- **(ℓ, δ)-minimizers.** An ℓ-mer is a minimizer if its strand-invariant hash is below δ·H. This is a property of the ℓ-mer alone,
  so the selection does not depend on context.
- **k-min-mers.** A sequence becomes the ordered list of its minimizers; a k-min-mer is *k* consecutive minimizers, hashed
  invariantly to reversal.
  - Defaults: k = 5, ℓ = 31, δ = 0.01, so a k-min-mer spans roughly k/δ ≈ 500 bp (derived from the density).
- **Index.** Only k-min-mers that occur **exactly once in the reference** are kept: a second occurrence empties the entry.
- **Matches.** Maximal runs of consecutive matching k-min-mers, found in one linear pass over the query.
- **Pseudochaining.** Keep the matches colinear with the highest-scoring match: same relative strand, ordered reference starts,
  and gap lengths on query and reference differing by less than *g*. This takes O(n) time, against O(n log n) for colinear
  chaining. A read is placed at mapQ 60 if its pseudochain has score ≥ μ = 11 or length ≥ β = 4.

### 6.2 Repeats and frequency [text]
- **Repeat robustness comes from two things together:** a long, sparse seed whose span exceeds most repeats, and indexing only
  seeds that are unique **in a reference**.
  - Figure 1: read k-mers of length 10–100 have tens to thousands of reference matches; k-min-mers have one to tens. Querying
    unique k-min-mers gives 1.05–1.30 candidate locations per read.
- **Unmapped reads are mostly in centromeres and satellites:** 94.4% of the 58,004 simulated human reads not mapped at Q60.
- **Stated limit.** Performance degrades markedly below 97% identity, and under 1% of reads map at Q60 below 93% identity, so it is
  "not suitable for mapping PacBio CLR reads at all" and possibly not for Nanopore.

### 6.3 Template items
- **Evidence beyond one shared seed:** each seed is itself a neighbourhood (*k* consecutive minimizers in order). Colinearity
  with a gap-length test is checked between seeds.
- **Cost:** linear seeding and pseudochaining. Against minimap2, 37 times faster on human and 410 times on maize.
- **Evidence:**
  - simulated HiFi at 99% accuracy (human 10×, maize 30×), with mapeval truth (correct if true and mapped intervals overlap by
    ≥ 10% of their union);
  - real HG002 HiFi, concordant with minimap2 in 99.8% of Q60 reads.
  - It is read-to-**reference** mapping, not read-to-read overlap.
- **Against the four requirements:**
  - new information: neighbourhood seeds and reference uniqueness;
  - efficiency: per read, no global budget;
  - repeat robustness: strong, but only with a reference and high identity;
  - independent validation: simulated truth plus concordance.

### 6.4 For LexicHash (R3 classes)
- **Derived: the mechanism does not survive CLR error rates.** A k-min-mer match needs *k* consecutive ℓ-mers intact in both reads.
  At about 10% error, as in NCTC, one 31-mer is intact with probability about 0.9³¹ ≈ 0.04 per read. Needing that for five
  consecutive minimizers in both reads makes a match vanishingly rare, which matches the stated failure below 93% identity. Only
  the *E. coli* HiFi sets are in mapquik's regime.
- **Engineering adaptation.**
  - "Unique in the reference" has no read-to-read counterpart without a reference. Its stand-in is frequency among the reads,
    which is the BELLA and SJS quantity again (§1.4, §4.4).
  - A LexicHash analogue of k-min-mers would tie several masks' picks that lie near each other on the read and agree in offset.
    That is a compound seed, which the strobemers reading (§7) and the AND-amplification note (§5.4) also cover.
- **Novelty boundary.** Long, sparse, reference-unique seeds are mapquik's. For read-to-read retrieval at CLR error, the
  sensitivity argument above rules the idea out, unless the neighbourhood evidence tolerates missing picks, which mapquik's exact
  consecutive matching does not.

## 7. Strobemers (Sahlin 2021)

[Sahlin 2021](https://doi.org/10.1101/gr.275648.121), *Genome Research* 31(11):2080–2094.

**How it was read.** [text], the whole main text, from PubMed Central PMC8559714 through the PubMed connector. Tables 1–2 are images,
and the supplement (Notes A–B, Figures S1–S4, Tables S1–S3) was not read. This is the full read that R1 asked for. It agrees with
the 7 Dec seed-paper notes and adds the read-to-genome correctness result (963 against 959 reads).

### 7.1 Formulation [text]
- **The seed.** A strobemer (n, ℓ, w_min, w_max) is *n* strobes of length ℓ.
  - The first strobe sits at a fixed position *i*. Strobe *j* is chosen from the window [i + w_min + (j − 2)w_max, i + (j − 1)w_max].
  - One strobemer is extracted per position, like k-mers.
- **Three ways to choose the strobes.**
  - *Minstrobes*: each later strobe is the minimizer of its own window.
  - *Randstrobes*: strobe *j* minimises h(m₁ ⊕ … ⊕ m_{j−1} ⊕ m′), implemented as ((t₁ + … + t′) & q) with a 16-bit mask.
  - *Hybridstrobes*: the previous strobe's hash mod x = 3 picks one of three sub-windows, then the minimizer inside it.
- **Stored hash.** h(m₁)/2 + h(m₂)/3 for order 2, and h(m₁)/3 + h(m₂)/4 + h(m₃)/5 for order 3; asymmetric, so permuted strobes differ.

### 7.2 Repeats and uniqueness [text]
- **The simulations exclude false matches by design.** They "only measure the raw ability to identify correct matches".
- **Uniqueness on human chromosomes 1–3** (Figure 2): strobemers are more unique than k-mers of the same extracted length for
  k ≥ 24, and order 3 is the most unique. The paper attributes this to the larger span. At k = 18 the strobemers are too short
  to be reasonably unique.
- **Read-to-read on ONT *E. coli*** (17% median error): correctness is the share of a NAM's span that lies inside the true
  overlap, from minimap2 read-to-genome placements.
  - With randstrobes (3, 10, 11, 100), 895 of 1,000 reads have correctness 1.0, against 759 with 30-mers.
  - Read-to-genome: 963 against 959.
  - The coverage measures count only the longest colinear chain, "to avoid overestimating coverage … owing to … repetitive
    regions".
- **Subsampling.** The advantage over k-mers shrinks as subsampling gets sparser (w = 10 to 20, Supplemental Table S1, not read).

### 7.3 Template items
- **Evidence beyond one shared seed:** each seed links strobes across a span of up to (n − 1)w_max + ℓ, about 100–200 bp in the
  experiments, tolerating indels between strobes.
- **Cost:** randstrobes are 1.5–2.5 times slower to build than k-mers in C++. StrobeMap uses about 6 times MUMmer's peak memory.
  It is per-query matching with no budget.
- **Evidence:**
  - SIM-R: 10,000 nt random strings at μ = 0.01, 0.05, 0.1, with equal substitutions, insertions and deletions, 1,000 replicates;
  - human uniqueness (Figure 2);
  - ONT cDNA against SIRVs, ONT *E. coli* to genome and read-to-read, and two *E. coli* genomes against MUMmer.
- **Against the four requirements:**
  - new information: span and indel-tolerant linking;
  - efficiency: no budget;
  - repeat robustness: only through larger span (uniqueness), not evaluated on repeat-induced pairs;
  - independent validation: the read-to-read correctness is the one measure of wrong-location matches, and randstrobes improve it.

### 7.4 For LexicHash (R3 classes)
- **Derived: span helps against short repeats only.** A linked seed spanning *W* bp is unique where the genome has no repeat
  longer than about *W*, so it removes matches inside short repeats and low-complexity sequence. A pair of reads sharing a 3 kb
  repeat copy shares strobemers inside it as readily as k-mers. Our false pairs could come from either kind:
  - Stage 1 shows they are mostly **non-overlapping** pairs;
  - the NCTC assemblies have their longest exact repeats at 1.5–13.3 kb;
  - how the repeated 32-mers split between short and long repeats was **not measured**.
- **Ours: information LexicHash loses, of this kind.** Each mask's evidence is a contiguous shared prefix of at most 32 bases, so a
  single match carries no span. Span beyond 32 bp enters only through several masks agreeing on one offset (offset clusters), which
  is an across-mask version of linking.
- **Direct transfer / engineering adaptation.**
  - A strobe-style mask (two linked parts) was considered in batch 31 and expected to fail under independent errors
    (`evaluation/PLAN_batch31.md` §0).
  - For repeat robustness, the relevant transfer would be span, and LexicHash already gets span from offset agreement across
    masks. So this is adaptation at most.
- **Novelty boundary.** Linked seeds and their uniqueness gain are Sahlin's, as are mapquik's k-min-mers for exact neighbourhoods.
  Nothing here separates long shared repeats from overlaps.

## Tier 2 decision

Tier 1 leaves one gap that the log names: **none of the seven papers selects candidates by frequency inside a bucketed retrieval
step under a budget.**
- DALIGNER, BELLA and minimap2 drop frequent k-mers before matching. SJS re-weights after all pairs are compared. MECAT caps per
  read.
- Tier 2 item 8 (Shasta) is tied to exactly this, so it was read.
- Items 9–11 are not tied to any gap the log names, so they were **not read**:
  - minimizer-space de Bruijn graphs: no graph representation is needed;
  - BLEND: window evidence in one key is covered by strobemers and mapquik;
  - consistent weighted sampling: no weighting design is being made.

## 8. Shasta (Shafin et al. 2020)

[Shafin et al. 2020](https://doi.org/10.1038/s41587-020-0503-6) (not read in full), *Nature Biotechnology* 38:1044–1053.

**How it was read.** [text] from PubMed Central PMC7483855 through the PubMed connector.
- The Methods sections that concern candidates were read in full: run-length encoding, markers, marker alignments, finding
  overlapping reads, the read graph, and the start of the marker graph.
- The rest (human assembly benchmarks, polishing) was searched for anything on repeats or candidate finding but not read line by
  line. It reports **no evaluation of the candidate-finding step itself**; results are assembly-level.

### 8.1 Formulation [text]
- **Markers.** Reads are run-length encoded. A random tenth of RLE 10-mers, closed under reverse complement, are the markers, and a
  read becomes its sequence of marker occurrences.
- **Features.** Runs of *m* = 4 consecutive markers, spanning about 52 raw bases.
- **LowHash.** In each of 10 iterations, every feature hash below a threshold (`hashFraction` = 0.01) puts the oriented read into
  that bucket. This is an index of low-hash features, which removes MinHash's bias against reads of very different lengths.
- **Two repeat rules at retrieval** (quoted in substance).
  - `maxBucketSize` = 10: "Buckets with more than this number of items are ignored", to "mitigate the effect of common repeats,
    which can result in buckets containing large numbers of unrelated oriented reads".
  - `minFrequency` = 2: a pair must be found in at least two iterations.
- **After alignment.** Marker k-mers occurring more than 10 times in either read are left out of the marker alignment. The read
  graph keeps only each read's *k* = 6 best alignments (k-nearest neighbours), because the full graph "suffers from high
  connectivity in repeat regions". Long repeats (segmental duplications) still cause wrong edges, which "the current Shasta
  implementation does not attempt to remove".

### 8.2 For LexicHash (R3 classes)
- **Direct transfer.** The rules map one-to-one:
  - `maxBucketSize` corresponds to skipping LexicHash prefix-tree nodes with more than a fixed number of reads at a given depth,
    the node-size quantity of §1.4 and §4.4;
  - `minFrequency` corresponds to requiring at least two masks;
  - the k-nearest-neighbour read graph is a per-read cap (as in MECAT, §3.4).
- **Novelty boundary.** A hard bucket-size cap during retrieval is published (Shasta), as a heuristic with a fixed value, no
  model and no evaluation of what it discards. A LexicHash version of it is transfer. It would be new only with a rule derived
  from the budget, together with a guarantee on what it keeps, which Shasta does not attempt.

## 9. Forward citations of LexicHash (citation-graph step)

- **How it was searched.** Semantic Scholar's API, through the fetch tool. OpenAlex refused the request from code, and the PubMed
  connector has no cited-by link. Semantic Scholar reports 10 citing records and listed 9.
- **Relevant:**
  - [Shen et al. 2025](https://doi.org/10.1038/s41587-025-02812-8), LexicMap, read in full below;
  - multi-context seeds for read mapping, [2024 preprint](https://doi.org/10.1101/2024.10.29.620855) (not read in full);
  - random subsequence sketching, [2025 preprint](https://doi.org/10.1101/2025.02.05.636706) (not read in full);
  - a 2026 review of hash functions in sequence analysis, [Genome Research](https://doi.org/10.1101/gr.281453.125) (not read in
    full).
- The other five are unrelated (two outside biology) or are general k-mer surveys.
- The two preprints marked "(not read in full)" were not read because nothing in the synthesis rests on them. By title, one is a
  similarity estimator and the other a review.

### 9.2 Multi-context seeds (Tolstoganov, Martin, Sahlin 2024)
**How it was read.** [account] of the bioRxiv full-text page (methods and results; the last 10% of the page, the references, not
read).
- **What it does** [account]. Randstrobes whose hash bits are split between strobes (40 of 64 bits for the base strobe). A seed
  with no full-hash match falls back to a partial match on the base strobe's prefix bits.
  - Seeds that occur at least 1,000 times in the index are hard-masked.
  - It maps Illumina reads of 50–500 nt to a reference in strobealign. Read-to-read overlap is not addressed.
- **For LexicHash.** A full match falling back to a shorter one is the same idea as LexicHash's variable-length prefix match. The
  repeat handling is a fixed frequency cutoff, as in DALIGNER and minimap2. **Nothing new for our question.**

### 9.1 LexicMap (Shen et al. 2025)
**How it was read.** [text], main text and Methods in full, from PubMed Central PMC13461342; the supplement was not read.
- **What it does** [text]. It reimplements LexicHash and uses 20,000 31-mer "probes" (LexicHash's masks) to choose seeds per
  genome. The probes are built so that every 7-bp prefix occurs, and seed deserts longer than 100 bp are filled with seeds about
  50 bp apart.
  - Queries match seeds by shared prefix *or suffix* of ≥ 15 bp. Anchors are chained with a minimap2-style function weighting
    0.1·l², then pseudo-aligned and aligned with WFA.
  - It aligns queries of ≥ 250 bp against up to 2.34 million prokaryotic genomes.
- **Repeats** [text]. Low-complexity k-mers are discarded with DUST (score 50). "All possible matches, including multiple copies of
  genes in a genome, are returned": repeats are wanted, not filtered.
- **There is no candidate budget and no read-to-read setting.**
- **For LexicHash.** LexicMap shows that positional chaining of LexicHash-style variable-length anchors works for alignment, and that
  suffix matching recovers matches broken inside the prefix. For our question it is an **engineering precedent**, not a competitor:
  it does no frequency- or repeat-aware selection, and no global budget.
