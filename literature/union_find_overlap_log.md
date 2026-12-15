# Reading log: union–find with offsets and parity, string graphs, best-overlap graphs

Started 15 Dec 2026. The purpose is to decide whether "offset + parity union–find" (direction B) models LexicHash's candidate overlaps, before any design or experiment. No experiments or implementation designs are made here.

**Convention.**
- **Established** means stated in a paper read here.
- **Ours** marks our extrapolation to LexicHash.
- "(not read in full)" marks a paper cited without a full read.

## How the papers were read

| Paper | Copy read | How |
|---|---|---|
| Tarjan 1975 | Berkeley technical report UCB/ERL M434 (1974), the report version of the JACM paper | Fetch tool's account of the full text. The JACM PDF was refused by the publisher site. |
| Lesbre et al. 2025 | Author copy (HAL, CC BY-SA), main text and appendices | Fetch tool's account, in two parts |
| Kececioglu & Myers 1995 | University of Arizona TR 92-37 (revised 1993), the report version of the Algorithmica paper | Fetch tool's account of the first ~100k characters. Math symbols were lost in extraction, so some bounds are unreadable. |
| Myers 2005 | Author manuscript "Building Fragment Assembly String Graphs" from MPI-CBG's publication server; the published version is behind a paywall | Fetch tool's account of the full text |
| Miller et al. 2008 | PubMed Central | Fetch tool's account of the full text |
| Koren et al. 2017 | PubMed Central | Fetch tool's account of the first 100k of 137k characters |

Exact numbers should be checked against the papers before reuse.

---

## 1. Tarjan 1975: the union–find analysis

[Tarjan 1975](https://doi.org/10.1145/321879.321884)

1. **Formulation.**
   - FIND(x) returns the name of the set containing x. UNION(A, B, C) merges A and B into C.
   - Each set is a tree whose root names it. "Weighted union": the smaller tree is attached to the larger. "Collapsing" (path compression): after a FIND, every vertex on the path is made a child of the root.
2. **Assumptions.**
   - Random-access machine. A UNION costs constant time; a FIND costs one plus its path length.
   - The main analysis uses n FINDs and n − 1 UNIONs.
3. **Complexity.**
   - With both rules, time is Θ(n α(n)) for n FINDs and n − 1 UNIONs, and O((m + n) α(n)) for m FINDs, where α is an inverse of Ackermann's function.
   - The lower bound holds for any union rule. The paper conjectures that no linear-time method exists.
   - The general bound for intermixed operations and other compaction rules is [Tarjan & van Leeuwen 1984](https://doi.org/10.1145/62.2160) (not read in full: the publisher refused the fetch).
4. **Contradictory or noisy constraints.** Not applicable: plain union–find stores only "same set or not". There is nothing to contradict, and no operation removes a merge.
5. **Transfers.** Near-constant amortised cost per edge for an insertion-only stream, which is what deep-to-shallow candidate processing produces.
6. **Needs adaptation.** Undoing a merge. Union–find has no split. "Set union with backtracking" (Westbrook & Tarjan, SIAM J. Comput. 1989) was seen in a search and not read.

## 2. Lesbre, Lemerre, Ait-El-Hara & Bobot 2025: labeled union–find

[Lesbre et al. 2025](https://doi.org/10.1145/3729298). This is the formal treatment of what programmers call "weighted" or "potential" union–find.

1. **Formulation.**
   - Each node maps to (parent, label). `find` returns the root and the label composed along the path, and compresses the path, recomposing labels as it does.
   - `get_relation(n, m)` is ℓₙ ; inv(ℓₘ) when n and m share a root, and "unknown" (⊤) otherwise.
   - `add_relation(n, m, ℓ)` merges two classes. If n and m are already in one class and ℓ differs from the implied relation, it calls a user-supplied `conflict` function.
2. **Assumptions for correctness.**
   - Labels must form a group under composition: associative, with an identity and inverses (their Assumption 2). The authors show associativity is forced if a relation is to be independent of the path taken.
   - Relations that are not exact bijections break the scheme: a composition that loses information cannot be represented.
   - Their Theorem 3.1: two nodes are related if and only if they are in the same tree, and `conflict` is called if and only if two paths between the same nodes carry different labels.
3. **Complexity.**
   - The data structure is a strict extension of union–find. With mutable maps, find is amortised O(1) in practice (randomised linking); with immutable maps it is O(log n).
   - Joining two structures costs O(Δ² log² n) (Theorem A.1).
   - No inverse-Ackermann bound is stated, and the cost of composing labels is not analysed.
4. **Contradictory or noisy constraints.**
   - Conflicts are not resolved by the structure. On a conflict the structure is left **unmodified**, so the first relation recorded stands.
   - Interval relations such as y − x ∈ [a, b] are explicitly **not** a group and cannot be labels (their Example 2.2).
   - Imprecision is instead carried as non-relational information attached to each class's root and combined at merges, under soundness conditions.
5. **Transfers.**
   - Their label groups include constant differences (y = x + k) and two-variable affine relations y = a·x + b with a ≠ 0 (rational). A relation with a = −1 is in that group, so a strand flip combined with an offset is a legitimate label.
   - **Ours.** Read-to-read relations are affine maps with a = ±1. Composition is (a₁, b₁) ∘ (a₂, b₂) = (a₁a₂, a₁b₂ + b₁), and the inverse is (a, −a·b). This is not commutative: the sign of one link changes how the next link's offset is added. So an independent parity bit plus an independently added offset is wrong; the offset must be composed with the sign. This answers question 2 in principle.
   - **Ours.** The coordinate convention matters. If each read's coordinate is its position from its own midpoint, reverse complementing the read is exactly x → −x. Measured from the read start, the flip is x → L − 1 − x, which brings the read length into every label.
6. **Needs fundamental adaptation.**
   - Our offsets are noisy and can have several clusters, which is precisely what the paper excludes from labels.
   - **Ours.** Options would be a point estimate as the label plus a tolerance applied only at conflict time, or keeping uncertainty beside the root as the paper does. Either way tolerance must grow along a path, because errors add up over composed links. The paper gives no rule for that.

## 3. Kececioglu & Myers 1995: orientation and layout with errors

[Kececioglu & Myers 1995](https://doi.org/10.1007/BF01188580). This addresses questions 2 and 3 directly.

1. **Formulation.**
   - The overlap graph has two vertices per fragment: the sequence and its reverse complement. Overlaps are dovetail or containment, in either orientation, each weighted by a likelihood score.
   - **ORIENT** partitions the fragments into forward and reverse sets so as to keep the greatest total weight of overlaps consistent with the partition.
   - **Layout** chooses a maximum-weight "dovetail-chain branching". Positions are then derived top-down within each arborescence (their Eq. 7); offsets are not stored on edges.
2. **Assumptions.**
   - Overlaps are alignments with an error rate of at most ε.
   - The likelihood rises with matches and falls with errors.
   - Thresholds in the experiments: match significance 10, error 5%.
3. **Complexity.**
   - **ORIENT is NP-complete**, polynomially equivalent to maximum-weight cut.
   - BRANCHING (layout) is NP-complete even with zero error.
   - The approximation for ORIENT is greedy: fragments are visited depth-first along a maximum-weight spanning tree, and each is placed on the side that keeps more weight. The approximation ratio was lost in text extraction.
   - An exact branch-and-bound solved 500 fragments.
4. **Contradictory constraints.**
   - Handled by optimisation: maximise the weight of the overlaps kept.
   - Conflicting branchings are split by Lawler's partitioning. A greedy repair keeps edges in decreasing weight, and uses union–find only to reject cycles.
   - Alternate solutions can be generated on demand.
5. **Transfers (ours).**
   - A greedy union–find that merges in decreasing confidence is the same kind of heuristic as their spanning-tree order. It has no guarantee: finding the largest consistent set of strand relations is NP-hard.
   - So confidence ordering alone cannot be sufficient in the worst case (question 3). The paper's answer is to search for alternatives or accept an approximation.
6. **Needs adaptation.**
   - Their edges are real alignments with known error. Ours would be sketch-level evidence with offsets uncertain by hundreds of bases.
   - Orientation is fixed in a separate phase before layout. They do not compose orientation and offset in one structure.

## 4. Myers 2005: the string graph and transitive reduction

[Myers 2005](https://doi.org/10.1093/bioinformatics/bti1114)

1. **Formulation.**
   - Contained reads are removed. Each remaining read gets two vertices, its begin (B) and end (E).
   - Each proper overlap adds two directed edges, labelled with the overhanging sequence. The graph is bidirected: a path must enter a read by one end and leave by the other.
   - A transitive edge f→h is one spelled by f→g→h. It is removed, which cuts edges by about the coverage depth.
2. **Assumptions.**
   - All overlaps of length ≥ τ at error ≤ ε are found (τ = 50 at ε = 2.5% in the example).
   - Reads are preprocessed to below ε error, sampled uniformly from both strands, from an isogenic genome.
   - Adjacency lists are sorted by edge length, and interval lengths are known.
3. **Complexity.**
   - Transitive reduction is worst case O(Σ_v tr.deg(v)·deg(v)), where tr.deg is the out-degree after reduction. That is O(E) expected under random sequence.
   - General transitive reduction is O(ED).
   - Copy numbers come from a minimum-cost flow, O(EV) worst case.
4. **Noisy constraints.**
   - Endpoint positions get a FUZZ of 10 bp.
   - The paper notes that approximate equality is not transitive, so its reduction adds extra checks.
   - Repeats are handled statistically. The A-statistic A(Δ, k) = Δ·n/G − k ln 2 is the log-odds of single versus double copy for a stretch of length Δ holding k reads; copy numbers then come from the flow.
5. **Transfers.**
   - **Established.** Only irreducible edges are needed to spell the assembly, so most true pairs are redundant for an assembler. This is a principled basis for spending a candidate budget on reads that still lack neighbours (Idea 1 from our earlier discussion).
   - **Established.** Repeats are recognised by read **density** along a layout (arrival rate), not by a read's degree or a component's size. This bears on question 4.
6. **Needs adaptation (ours).**
   - Transitive reduction needs edge lengths. LexicHash candidates have none, unless offsets from coherence stand in for them.
   - FUZZ is 10 bp. Our coherence tolerance is ±500 bp, so a reduction at that resolution could remove true edges. The paper's own note that approximate equality is not transitive warns about exactly this.

## 5. Miller et al. 2008: the best overlap graph (BOG)

[Miller et al. 2008](https://doi.org/10.1093/bioinformatics/btn548)

1. **Formulation.**
   - Overlaps are at least 40 bp at ≤ 1.5% error. Each read end keeps one outgoing edge, its best overlap: the most bases spanned. Ties go to lower error, then read ID. Mutual best is not required.
   - Contained reads are set aside and added later.
   - Unitigs are built greedily from the reads with the most reachable reads, following paths until an end or an already-assigned read. Cycles are broken by deleting one edge arbitrarily.
2. **Assumptions.** Overlaps are accurate (1.5% error) and reads are trimmed to a trusted range.
3. **Complexity.**
   - Directed path following is linear. The authors note that following bidirected paths would not be.
   - No overall bound is given.
4. **Contradictory constraints.**
   - Unitigs are first built "promiscuous", then split. Paths are broken where they meet a long path, or where the arrival rate doubles at path intersections.
   - Mate pairs outside mean ± 5 SD or in the wrong orientation count as violations; contained reads that violate are ejected, and unitigs break where violations exceed a threshold.
   - The authors call the BOG "a drastic and lossy data reduction", whose arbitrary tie-breaking can lead away from the global optimum.
5. **Transfers.**
   - **Established.** One best neighbour per read end is enough to start a layout, and wrong greedy joins are repaired afterwards by splitting, using evidence the greedy step did not use.
   - **Ours.** For question 3 this points to "commit greedily, then audit and split", rather than refusing to merge.
6. **Needs adaptation.** BOG needs real overlap lengths and accurate overlaps (1.5% error). Neither is available at sketch level on raw reads.

## 6. Koren et al. 2017: Canu's Bogart and MHAP's weighting

[Koren et al. 2017](https://doi.org/10.1101/gr.215087.116)

1. **Formulation.**
   - Bogart builds a best overlap graph: the longest dovetail overlap per read end.
   - The overlap-error cutoff is adaptive: the median plus six MADs of the best-edge error distribution, typically below 2% on corrected PacBio reads.
   - Reads not fully covered by overlaps below the cutoff are flagged as possibly chimeric and excluded, as are reads with a large size difference between non-mutual best overlaps.
   - Initial contigs are maximal non-branching paths. Each contig gets a local error profile (median and MAD per window).
2. **Assumptions.**
   - Reads are corrected before assembly (raw error 10–20%).
   - The greedy BOG "can be misled by repeats that are longer than the overlap length".
3. **Complexity.**
   - No asymptotic bound. A mammalian BOG fits in 64 GB.
   - Comparing two bottom sketches costs O(s).
4. **Contradictory constraints.**
   - Non-best overlaps to reads outside a contig, with error near the local profile, mark alternative branch points.
   - A branch stands if a spanning read or overlap supports it, or if no competing overlap of similar quality exists. Otherwise the region is split into at least three contigs and labelled an unresolved repeat.
5. **Transfers.**
   - *[Version clarified in Addendum 2.]* **Established.** MHAP, Canu's MinHash overlapper, weights each k-mer by tf-idf (w = tf × idf, idf log-scaled, a = 0.9, idf_max = 3). A k-mer with weight w is hashed w times, so heavily weighted k-mers are chosen more often and repetitive k-mers rarely, without masking.
   - **Ours.** This is a published precedent for direction A's "down-weight common strings", the problem we measured on the malaria reads.
   - MHAP itself, [Berlin et al. 2015](https://doi.org/10.1038/nbt.3238) (not read in full; Crossref lists an erratum), should be read before relying on its details.
6. **Needs adaptation.** The approach depends on corrected reads and alignment-level error profiles. A sketch-level analogue would need an error model for offsets and match lengths.

---

## What the reading settles on the four questions

**1. Noisy offsets.**
- *Established:* exact group labels are required. Interval relations are not labels, and imprecision is kept beside the root (Lesbre et al.). Approximate equality is not transitive (Myers).
- *Ours:* a noisy offset cannot be a union–find label directly. Any tolerance must grow along composed paths. Multiple offset clusters, from repeats or the self-duplicated reads, fall outside the model.
- *Open:* no paper read gives a rule for growing the tolerance with path length.

**2. Coupling strand and offset.**
- *Established:* two-variable affine labels y = a·x + b with a ≠ 0 form a valid label group (Lesbre et al.).
- *Ours:* reads relate by a = ±1 maps, which compose non-commutatively. Measuring from read midpoints makes a strand flip exactly x → −x.
- *Not yet derived:* the coordinate map for a LexicHash candidate built from a reverse-complement row and a matched start position.

**3. Early wrong merges.**
- *Established:*
  - Choosing the largest consistent set of orientations is NP-complete; greedy spanning-tree order is the standard approximation (Kececioglu & Myers).
  - Labeled union–find keeps the first relation and only signals conflicts (Lesbre et al.).
  - Assemblers commit greedily, then split using evidence the greedy step did not use: path intersections, arrival rate, spanning reads, mates (Miller et al.; Koren et al.).
- *Ours:* confidence ordering alone cannot give a guarantee. Any design needs an audit-and-split step, or a structure that supports backtracking (Westbrook & Tarjan 1989, not read).

**4. Component size and degree.**
- *Established:* repeats are recognised by read density along a layout: arrival rate and the A-statistic (Myers; Miller et al.). None of the papers read uses component size or raw degree.
- *Ours:* this supports the concern that degree and component size add little on their own. Density needs offsets, which ties question 4 back to direction B.

## Bearing on directions A, B and C (no design)

- **A, 2-mask bands.** This reading does not cover LSH banding. Still to read: Broder 1997; Indyk & Motwani 1998; *Mining of Massive Datasets* chapter 3; MHAP 2015. MHAP's tf-idf weighting is a related precedent for suppressing common strings.
- **B, offset + parity union–find.** The mathematics exists (an affine label group), but noisy and multi-cluster offsets are outside it. The global problem with contradictions is NP-hard. *[Narrowed in Addendum 1.]* The published practice is commit-then-split.
- **C, combined.** Kececioglu & Myers order merges by evidence weight, which suggests that the quality of the first merges decides much of the outcome. That supports looking at C. Nothing read shows that banding and offset union–find are complementary.

## Found and not read

- Tarjan & van Leeuwen 1984, the general union–find bounds (publisher refused the fetch).
- Westbrook & Tarjan 1989, set union with backtracking (relevant to undoing merges).
- [Berlin et al. 2015](https://doi.org/10.1038/nbt.3238), MHAP.
- Schmitt et al. 2013, a hierarchical heuristic for the orientation problem robust to errors (arXiv:1307.0541).
- Holm, de Lichtenberg & Thorup 2001, deferred by decision: deletions are not needed. *[Reconsidered in Addendum 2.]*

## Addendum 1 (15 Dec 2026): scope of the hardness result

This corrects the line under direction B marked *[Narrowed in Addendum 1]*, and the same wording in the chat summary.
- Kececioglu & Myers prove NP-completeness for **ORIENT**: choosing a strand for every fragment so as to keep the maximum total weight of consistent, alignment-verified overlaps. BRANCHING (their layout problem) is NP-complete as well.
- That does not show that LexicHash candidate retrieval, or any particular offset + parity union–find variant of it, is NP-hard. Our problem differs in its inputs (sketch-level evidence, uncertain offsets), its objective and its output (a candidate list, not a layout).
- What carries over is weaker. If a design asks for a globally consistent strand assignment that maximises the kept evidence weight, that subproblem contains ORIENT. Greedy merging then has no worst-case guarantee unless the design avoids that formulation.

## Addendum 2 (15 Dec 2026): MHAP version and the dynamic-connectivity deferral

Both points come from the second reading pass, `literature/coordinate_map_and_lsh_log.md` (Sections 2.4 and 2.5).
- **MHAP version.** The tf-idf weighting is in the MHAP version described by Koren et al. (2017). The original MHAP preprint (Berlin et al., bioRxiv 2014; Nature Biotechnology 2015) instead **excludes** k-mers above 0.001% of all k-mers before hashing, and describes no weighting.
- **Holm, de Lichtenberg & Thorup.** Rollback union–find undoes merges only in last-in, first-out order. Undoing an arbitrary earlier union is a separate problem (O(log n) worst case). If an audit step must remove a wrong merge while keeping other redundant evidence, the general problem is edge deletion in a graph: fully dynamic connectivity. The deferral is reconsidered on that ground. It is still only a reading item.
