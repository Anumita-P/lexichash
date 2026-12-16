# Reading plan: repeat-aware candidate retrieval under a global budget (16 Dec 2026)

**Status: proposed, not approved. Nothing below has been read for this plan.** No experiment and no design follows from it
until the reading is reviewed.

## The question the reading must answer

From `evaluation/results/offset_validation/DECISION_NOTE.md` (Addendum 1):
- False pairs take 24.4% of the NCTC budget, and removing them would recover most of the missed recall.
- LexicHash's own key-level signals barely separate false from true pairs (C3).

So: **which evidence that sketch construction discards or compresses can separate genuine shared neighbourhoods from
repeat-induced matches, at a cost that fits the global budget T = αn?** Combining the existing signals into heuristics is ruled
out.

## What is extracted from every paper (same template, in the per-paper log)

1. **Formulation.** What a candidate is, what evidence scores it, and the exact rule, with equations as written.
2. **Evidence beyond one shared seed.** Positional order, co-occurrence within a window, diagonal or offset consistency,
   k-mer frequency, or none.
3. **Repeats and frequency.** How repeated k-mers or seeds are handled (masking, weighting, bounds), and the assumption behind it.
4. **Cost.** Time and space, and whether the method works under a fixed global candidate budget or per query.
5. **Evidence for it.** Data sets, ground truth and the metrics actually reported. What the experiments establish and what they
   do not.
6. **Against the four requirements** (Addendum 1):
   - new information;
   - efficiency under T = αn;
   - robustness to repeats;
   - independent validation of actual recall.
7. **For LexicHash.** What transfers as is; what needs fundamental adaptation to masks, lexicographic prefix matching and MAXY;
   and the **novelty boundary**: what a LexicHash variant using this idea would still have to add to be new.

Every claim is tagged as read from the paper ([text] or [account], as in earlier logs), derived by us, or ours (interpretation).
A paper not read in full is marked "(not read in full)" wherever it is cited.

## Tier 1: read in full

These carry the question. Order: the benchmark's own method first, then the closest offset or position-based filters, then
frequency-aware seeding, then order- and window-preserving sketches.

| # | Paper | Why it is on the list |
|---|---|---|
| 1 | [Baharav et al. 2020](https://doi.org/10.1016/j.patter.2020.100081), Spectral Jaccard Similarity, *Patterns* | The method behind the NCTC benchmark. It modifies MinHash similarity to resist repeat and k-mer-frequency bias, so it sets the first novelty boundary. |
| 2 | [Myers 2014](https://doi.org/10.1007/978-3-662-44753-6_5), DALIGNER, WABI (LNCS) | Diagonal-band filtering counts seed hits that agree on a diagonal before any alignment. This is the closest published analogue of LexicHash's offset consistency. |
| 3 | [Xiao et al. 2017](https://doi.org/10.1038/nmeth.4432), MECAT, *Nature Methods* | Scores candidates by the consistency of distances between matched k-mers, i.e. positional evidence without full alignment. |
| 4 | [Guidi et al. 2021](https://doi.org/10.1137/1.9781611976830.12), BELLA, SIAM ACDA21 | Chooses "reliable" k-mers by a frequency range derived from a model of coverage and error, excluding repeat k-mers with a stated bound. |
| 5 | [Marçais et al. 2019](https://doi.org/10.1093/bioinformatics/btz354), Order Min Hash, *Bioinformatics* | Keeps the relative order of sampled k-mers in the sketch: order information that MinHash discards. |
| 6 | [Ekim et al. 2023](https://doi.org/10.1101/gr.277679.123), mapquik, *Genome Research* | Seeds made of several consecutive minimizers, which are rarely repeated even when single minimizers are. |
| 7 | [Sahlin 2021](https://doi.org/10.1101/gr.275648.121), strobemers, *Genome Research* | Seeds linking k-mers across a window: neighbourhood evidence that tolerates indels. |

## Tier 2: read only if Tier 1 leaves a specific gap (each tied to one)

| # | Paper | Gap it would fill |
|---|---|---|
| 8 | [Shafin et al. 2020](https://doi.org/10.1038/s41587-020-0503-6), Shasta, *Nature Biotechnology* | Candidate selection by MinHash over marker k-mers with bucket-frequency limits, i.e. frequency-aware selection at scale |
| 9 | [Ekim et al. 2021](https://doi.org/10.1016/j.cels.2021.08.009), minimizer-space de Bruijn graphs, *Cell Systems* | Reads represented as minimizer sequences, if the order-based ideas need a graph representation |
| 10 | [Firtina et al. 2023](https://doi.org/10.1093/nargab/lqad004), BLEND, *NAR Genomics and Bioinformatics* | Hashing sets of nearby seeds to one value (SimHash), if window evidence must fit into a single key |
| 11 | [Ioffe 2010](https://doi.org/10.1109/icdm.2010.80), improved consistent weighted sampling, ICDM | Theory of frequency-weighted MinHash, if a weighting of picks is considered |

## Already read in this project (reused, not read again)

- Winnowmap and Winnowmap2 (weighted minimizers, frequent-seed masking); minimap and minimap2 (frequency filter, chaining);
  MHAP's second stage; Canu's Bogart; the best-overlap and string graphs; top-k retrieval (threshold algorithm, set similarity
  join).
- These are in the existing logs under `literature/`, and their findings enter the synthesis by reference.
- [Greenberg et al. 2023](https://doi.org/10.1093/bioinformatics/btad652) (LexicHash) is the baseline.

## Out of scope

- Assembly-graph repeat resolution (hifiasm, LJA and the like): it acts after candidates are chosen, not on the budget.
- Full alignment-based overlappers' dynamic programming.
- Dynamic connectivity and union–find, already closed by Stage 1.

## Rules

- Each paper is read in full by the routes used before: connector, publisher, OpenAlex-listed free copy, preprint. No curl and no
  client of our own. A paper that cannot be read in full is marked, and you are asked for it at the end.
- DOIs above were checked against their Crossref records, matching title, first author and year. Retraction and correction
  status is checked again at reading.
- The log is `literature/repeat_aware_retrieval_log.md`, one section per paper in the template above. The assumptions log is
  updated where a paper confirms or contradicts one of its entries.

## Deliverable

1. The per-paper log.
2. A one-page synthesis.
   - Rows: each kind of discarded evidence (positional order, window co-occurrence, diagonal or offset consistency, k-mer
     frequency).
   - Columns: the papers that use it, its cost, how it did against the four requirements, and whether LexicHash's masks,
     prefix tree and MAXY could carry it.
   - It ends with **at most three candidate directions**, each with its novelty boundary against the Tier 1 papers, and with no
     design and no experiment.

You choose among them before anything is built. "None is credible" remains a permitted conclusion.

## Your decisions

- **The Tier 1 list.** Seven papers. Drop or add before reading starts. The default is these seven, in this order.
- **Tier 2.** Read only when Tier 1 leaves a gap that the log names, or read all four. The default is conditional.
- **Scope.** Assembly-graph repeat resolution is excluded by default. Including it would widen the question beyond the budget.
