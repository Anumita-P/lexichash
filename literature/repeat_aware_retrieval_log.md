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
- The DDF and all parameters below therefore come from the authors' code [code]: `xiaochuanle/MECAT` (GitHub, shallow clone of
  the default branch, 16 Dec 2026), `src/mecat2pw/pw_impl.cpp`, `pw_impl.h`, `pw_options.cpp`.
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
