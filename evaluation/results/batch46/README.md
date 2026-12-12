# Batch 46: what the large P. falciparum groups are, and where selected positions fall (12 Dec 2026)

Measurement of existing data only. No retrieval change, no new method run.

**Data and settings.**
- 2000 P. falciparum CLR reads (`pf_reads.fasta`, as in batch 45).
- Truth from `LexicHash-main/data/p_falciparum/ground_truth.txt`.
- Seed-1 masks, 500 masks, k from 14 to 32, as batches 41-45.
- Groups as in batch 45: rows (reads and their reverse complements) whose sketch value shares its first 14 bases in one mask. "Large" = 10 or more rows.
- A **sighting** is a pair of rows from two different reads in one group.
- A **key** is a read pair with a strand label.
- A **matching mask** for a key is a mask where the pair's values share at least 14 bases.

**Files.**
- `batch46_pf_groups.ipynb`: every cell with its outputs.
- `../../pf_groups/pf_groups_analysis.py`: shared functions.
- `../../pf_groups/sketch_positions.cpp`: position reconstruction.
- `categories.csv`, `groups.csv`, `positional_by_category.csv`, `unfiltered_alignment_check.csv`: tables.
- `truth_pairs_positions_summary.csv`, `positions_*.csv.gz`: per-pair positional data.
- `examples.md`: sequence-level examples.
- `fig_pf_groups_positions.png`: the figure.

![Large groups and positions](fig_pf_groups_positions.png)

The figure has three panels:
- (a) Share of the 660,944 large-group sightings and of the 3,126 large groups in each category. No sighting fell in the two aligned categories (missed overlap, shared repeat), so they are not drawn.
- (b) Share of keys matching in at least x masks: truth keys among large-group keys, three unsupported categories, and 300 random read pairs.
- (c) Among keys with at least 2 matching masks, the share whose matches sit on one offset (at least 80% within 500 bp of the median).

## 1. Position availability (measured)

**What the stored output holds.** The sketch run writes `sketches.txt` (values only), `pairwise_results.txt` and the mask file. No selected positions are stored.

**Reconstruction.** Positions were reconstructed by `sketch_positions.cpp`, which compiles the sketch-speed `lexic_hash.cpp` unchanged and calls its own selection functions (`get_candidate_locs_fast`, `extend_candidates`, `hash_val`). Checks:
- The values recomputed at the reconstructed positions equal the stored sketches (made by `lh_sa`, the suffix-array implementation) in **2,000,000 of 2,000,000** (row, mask) cells.
- The reference first phase (`get_candidate_locs`) gives the same position on 50,000 cells (50 reads), with 0 disagreements.
- On 20,000 random cells, the decoded value equals the read's 32-mer at the position in 19,960. The other 40 are padded read-end cells whose prefix agrees. *[Clarified: Addendum 1, D5.]*
- Ties (several equal candidates; the first is kept) occur in fewer than 0.005% of cells.

**Correction to batch 45.** Sketch values hold raw base codes (`hash_val`: val = 4·val + seq[i]). They do not hold mask ranks. Batch 45's composition step decoded them as ranks (base = code + mask mod 4), which gave the true 14-mer in 0 of 5000 cells checked.
- Its low-complexity vs repeat-like split (1.5% / 53% of sightings) therefore tested the wrong strings, and is withdrawn.
- Its "genuine" share used only recorded overlaps and is unaffected.
- The group counts and volumes (3,126 groups, 660,944 sightings) are reproduced exactly here.

## 2. Classification of the large groups

### Evidence used, per sighting

Applied in this order:
1. **recorded overlap:** the key has a ground-truth line on its strand.
2. **Aligned evidence:** official minimap2 2.31 `-x ava-pb` (default filter, `mid_occ` 233) has a chain for the key that scores **≥ 1000**. Its geometry gives:
   - overhang ≤ mapped length: **missed overlap**;
   - overhang > 2 × mapped length: **shared repeat (aligned)**;
   - between the two: **ambiguous**.
   
   Truth or a supported chain on the other strand only also counts as **ambiguous**.
3. **low complexity:** with no alignment evidence, the 64-base window around the selected 32-mer has an sdust score ≥ 20 (minimap2's sdust default) or a period-1-6 self-match ≥ 0.8, in either read.
4. **over-represented / composition / unexplained:** the group's 14-mer is counted in all rows (both strands; 107.9M windows) and compared with an order-3 Markov expectation fitted on the same reads:
   - ratio ≥ 10: **over-represented, not aligned**;
   - ratio < 3: **expected by composition**;
   - otherwise: **unexplained**.

A group takes the category of at least half of its sightings, otherwise "mixed".

**Calibrating the alignment evidence (measured).**
- **Why miniasm's overhang rule could not be used.** Its rule (overhang ≤ 1000 bp; Li 2016 Algorithm 5) assumes trimmed reads. On these untrimmed CLR reads, true pairs' chains have a median overhang of 3,302 bp, so most true pairs would be called internal.
- **Geometry rule.** Overhang relative to mapped length was used instead. For truth keys: median 0.29, 90th percentile 1.03. For mapped pairs with no record: median 5.8.
- **Why a chain-score floor.** *[Renamed and given intervals: Addendum 1, D4.]* Lifting the occurrence filter (`-f 1000000`) over all reads did not finish (stopped after 5.5 min at 4.2 GB, no output). It was therefore run per pair on samples:

  | Sample (unfiltered, per pair) | pairs | any chain | median chain score | score ≥ 1000 and overlap-like |
  |---|---|---|---|---|
  | truth keys | 300 | 0.997 | 3,849 | 0.807 |
  | random read pairs (no group, no record) | 300 | 0.837 | 345 | 0.017 |
  | expected by composition | 300 | 0.973 | 415 | 0.007 |
  | unexplained | 300 | 0.980 | 391 | 0.007 |
  | over-represented | 300 | 0.960 | 464 | 0.020 |
  | low complexity | 300 | 0.773 | 389 | 0.003 |
  | default-run "missed overlap" (weak chains) | 35 | 1.000 | 433 | 0.057 |

  Without the filter, almost any two reads get a weak chain. Only chains scoring ≥ 1000 separate truth (81%) from random pairs (1.7%), hence the floor.

`unfiltered_alignment_check.csv` holds this table.

### Result (measured; thresholds 3 and 10)

| Category | sightings | share | groups | share |
|---|---|---|---|---|
| expected by composition | 456,387 | 0.691 | 2,808 | 0.898 |
| unexplained | 109,597 | 0.166 | 229 | 0.073 |
| over-represented, not aligned | 68,122 | 0.103 | 75 | 0.024 |
| low complexity | 16,709 | 0.025 | 7 | 0.002 |
| recorded overlap | 8,956 | 0.014 | 6 | 0.002 |
| ambiguous | 1,173 | 0.002 | 0 | 0 |
| missed overlap (aligned) | 0 | 0 | 0 | 0 |
| shared repeat (aligned) | 0 | 0 | 0 | 0 |
| mixed | — | — | 1 | 0.0003 |

`categories.csv` holds this table. Notes:
- Of the recorded-overlap sightings, 4,205 belong to truth keys (alignment fraction ≥ 0.2).
- 1,337 sightings whose only alignment was a chain scoring under 1000 count as having no alignment.
- **Threshold sensitivity:**
  - at thresholds 2 and 5, composition takes 57.8% of sightings and 77.4% of groups, and unexplained 20.6% and 17.7%;
  - at thresholds 5 and 20, composition takes 78.4% and 95.0%;
  - the other categories do not change.

### Other measurements
- **Sequence context.** Windows of large-group cells: sdust ≥ 20 in 0.13% (random cells 0.0%); tandem self-match ≥ 0.8 in 0.69% (random 0.03%); median A+T 0.83 (all reads 0.78).
- **Group strings.** The 14-mers occur a median 25 times in the reads, with obs/exp at 10/50/90/99th percentiles of 0.64 / 1.23 / 3.08 / 93.
- **Masks.** Large-group sightings per mask (median) rise with the number of A/T preferred bases among a mask's first 14 positions:

  | A/T among first 14 | 4-7 | 9 | 10 | 11 | 12 |
  |---|---|---|---|---|---|
  | median sightings per mask | 45-152 | 707 | 1,327 | 3,789 | 14,644 |

- **Agreement with the mask.** A group's 14-mer agrees with its mask's preferred string at a median of 9 of 14 positions.
- *[Withdrawn as evidence: Addendum 1, D3.]* **Geometric bound.** If all reads came from one 23.3 Mb genome at uniform coverage, about 4,632 read pairs would overlap at all. The truth file records 12,125 pairs. Large groups hold 584,914 distinct keys.

## 3. Selected positions (measured)

**Truth keys with a supported overlap-like chain** (chain score ≥ 1000, overhang ≤ mapped length): 2,494 of 3,568.
- **Matching masks per pair:** 10/25/50/75/90th percentiles 5 / 9 / 14 / 20 / 27. 13 pairs have none and 18 have one.
- **Pooled matching masks** (38,002):

  | Where the matched segment lies | share |
  |---|---|
  | inside the overlap in both reads | 0.923 |
  | inside in one read only | 0.019 |
  | inside in neither (the non-overlapping ends) | 0.059 |

  Within 100 bp of the chain's diagonal: 0.572. Within 500 bp: 0.907.
- **Per pair:** the share of matching masks inside both reads has a median of 1.0 (10th percentile 0.75).
- **Over all 500 masks, matching or not,** a read's selected 32-mer lies inside its overlap in 0.53 of masks on average. Its overlap covers 0.56 of the read on average (r = 0.93 across reads). Selection itself ignores the overlap. Matches occur mostly when both reads select within it.
- **Offset coherence** (pairs with ≥ 2 matching masks): the median share within 500 bp of the median offset is 0.96 (within 100 bp: 0.66).

*[Denominators: Addendum 1, D5.]* **All 584,914 large-group keys**, by the majority category of their sightings (`positional_by_category.csv`):

| Keys | n | 1 matching mask | ≥ 2 | ≥ 5 | one offset (≥ 80% within 500 bp), given ≥ 2 | max shared ≥ 20 bases |
|---|---|---|---|---|---|---|
| truth keys among them | 2,207 | 0.026 | 0.974 | 0.913 | 0.746 | 0.885 |
| recorded overlap | 5,754 | 0.138 | 0.862 | 0.616 | 0.606 | 0.677 |
| expected by composition | 408,321 | 0.771 | 0.229 | 0.001 | 0.101 | 0.041 |
| unexplained | 91,045 | 0.856 | 0.144 | 0.000 | 0.060 | 0.059 |
| over-represented | 62,862 | 0.672 | 0.328 | 0.001 | 0.154 | 0.145 |
| low complexity | 15,873 | 0.742 | 0.258 | 0.001 | 0.141 | 0.224 |
| random read pairs (both strands) | 600 | 0.095 | 0.008 | 0 | — | 0.002 |

The "1 matching mask" column is the share of keys with exactly one matching mask; the others are shares of keys too.

## 4. Interpretation (not measured)

- *[Reworded: Addendum 1, D2.]* **Most large groups come from composition.** They are strings that a mask ranks first and that are common in an AT-rich genome, not repeats and not missed overlaps. Three observations support this:
  - their 14-mers occur about as often as the order-3 composition model predicts;
  - group volume rises steeply with the number of A/T bases a mask prefers early;
  - their pairs align no better than random read pairs.
- *[Wording: Addendum 1, D5.]* **About a tenth of sightings involve over-represented strings,** for example `TCCTCCGTTGTTGTTG...` in 220 of 2000 reads. These are consistent with short multi-copy repeat motifs too short to align. Without a reference, it cannot be shown that these are copies of one repeat family.
- *[Narrowed: Addendum 1, D3, D4.]* **Missed true overlaps are a negligible share.** No large-group pair without a record has a supported alignment, the sensitive check stays at the random-pair rate, and the geometric bound allows at most a few thousand overlapping pairs among 584,914 keys.
- *[Re-centred and audited: Addendum 1, D1, D6.]* **Position evidence that already exists does separate true pairs**, mainly through how many masks match:
  - true pairs match in a median of 12-14 masks, inside the overlap and on one offset;
  - about three quarters of unsupported pairs match in exactly one mask (one collision of 14-19 bases), so no positional pattern exists to test.
  
  Among pairs with at least two matches, offset coherence adds separation (0.75 vs 0.06-0.15). The match count is already what the count and likelihood scores use. Coherence would be the new information.
- **The B3 caution still applies:** a coherent diagonal does not show an overlap. The case of two reads sharing one long repeat copy could not be tested here (no reference coordinates).

## 5. Unresolved

1. The composition call rests on an order-3 Markov expectation fitted on error-containing reads. Sketching reads simulated from that model would test it directly, but that is a new experiment and was not run.
2. Whether the over-represented strings are copies of one repeat family, and whether coherent unsupported pairs share one repeat copy, needs read positions on a reference. None is in the repository.
3. The truth file records 12,125 pairs against a uniform-coverage bound of about 4,632. How it was built is not documented here (repeats? uneven coverage? more than one genome?).
4. "Unexplained" includes near-low-complexity strings that the sdust threshold misses. Its largest group is `TTTTGTTTGTTTTT`, with sdust about 8. The split between low complexity and unexplained depends on that threshold.
5. The geometry rule and the 1000 chain-score floor were calibrated on this dataset's truth and random pairs. They are not general rules.
6. One mask seed only; strand-labelled keys; truth from the original authors.

## Addendum 1 (12 Dec 2026, after review; version 2 of this report)

The text above is left as written; the items below correct or qualify it. New cells: `batch46_addendum1.ipynb`. New table:
`coherence_stratified.csv`. `unfiltered_alignment_check.csv` now carries 95% Wilson intervals.

**D1. Offset coherence is the finding; match count is not new.**
- How many masks match is already what the count and likelihood-style scores use. Offset coherence is the information those scores do not use.
- Coherence is defined only for keys with at least 2 matching masks, so every coherence share must be read beside the share of keys that qualify:

  | Keys | share with ≥ 2 matching masks | one offset, given ≥ 2 |
  |---|---|---|
  | truth keys in large groups | 0.974 | 0.746 |
  | expected by composition | 0.229 | 0.101 |
  | unexplained | 0.144 | 0.060 |
  | over-represented | 0.328 | 0.154 |
  | low complexity | 0.258 | 0.141 |

**D2. Composition: association, not cause.**
- **Supported:** large-group formation is strongly associated with AT-rich composition interacting with each mask's preferred bases.
- **Not established:** that composition alone accounts for the groups. An order-3 Markov model predicts how often strings occur, not how often the lexicographic selection picks them or how large the groups become.
- The test of that is to sketch reads simulated from the model with the unchanged code. It has not been run.
- The interpretation in Section 4 should read "most large groups are associated with composition", not "come from composition rather than repeats".

**D3. The geometric bound is withdrawn as evidence.**
- 12,125 recorded pairs against the uniform-coverage estimate of 4,632 means that estimate's assumptions do not match how the truth file was made. It is not an upper bound.
- **What the paper says** (main text, via PubMed): truth for P. falciparum came from minimap2, and DALIGNER for NCTC; a truth pair has alignment fraction a / (l1 + l2 − a) ≥ 0.2; each data set was downsampled so that a read overlaps roughly 0.5-2% of the reads; details are in Supplementary Section B. The authors also say the minimap2 truth may be far from perfect.
- **Not read:** Supplementary Section B. The fetch service was rate-limited twice.
- **Measured here:**
  - The truth file records partners for 0.61% of reads on average (12.1 per read), inside the paper's 0.5-2%.
  - 6,220 of its lines pair a read with its own reverse complement.
  - 3,701 read pairs have a default minimap2 chain scoring ≥ 1000. All are recorded, and 2,353 are truth pairs. Uniform coverage would need a 29.2 Mb genome for that count, and 34.0 Mb for the 3,175 truth pairs. Both are compatible with a 23 Mb genome at about 2x.
  - The remaining 8,424 recorded pairs have short recorded alignments (median 2,010 bp; alignment fraction median 0.055; 9.8% at ≥ 0.2), and default chains with a median score of 226.
  - Read identifiers span spots 24-99,978 of SRR3194822 in increasing order, with a median gap of 32.
- **Interpretation, not established:** the excess of recorded pairs is mostly short local alignments, not end-to-end overlaps. The read IDs look like a spread sample of the run rather than a selected region. How the file was built remains unknown until Section B is read.
- **What remains of the missed-overlap argument:** only the empirical evidence. No unrecorded large-group pair has a supported default chain. The sampled unfiltered checks sit near the random-pair rate (D4). Few unsupported keys match in more than one mask.

**D4. The alignment criterion, named and bounded.**
- The chain-score floor is a **dataset-calibrated supported-chain criterion**, not a general overlap criterion.
- The unfiltered check is **a sample of 300 pairs per category**. It was not run over all large-group pairs. Its proportions with 95% Wilson intervals:

  | Sample | supported and overlap-like | 95% interval |
  |---|---|---|
  | truth | 242/300 | 0.758-0.847 |
  | random pairs | 5/300 | 0.007-0.038 |
  | composition | 2/300 | 0.002-0.024 |
  | unexplained | 2/300 | 0.002-0.024 |
  | over-represented | 6/300 | 0.009-0.043 |
  | low complexity | 1/300 | 0.001-0.019 |

  The category rates cannot be told apart from the random-pair rate: 0.7% vs 1.7% is not a difference. They are far below truth.
- The criterion itself misses about 19% of truth pairs.

**D5. Clarifications.**
- **Denominators.** The positional table counts keys that appear in large groups. Its 2,207 truth keys are the truth keys among the 584,914 large-group keys. The 2,494 of 3,568 in Section 3 are all truth keys, wherever they appear, that have a supported overlap-like chain.
- **The 40 cells are not reconstruction failures.** The reconstruction is validated by exact equality of all 2,000,000 recomputed values with the stored ones, padding convention included. In those 40 cells the selected suffix runs past the read end, so the value's tail is the mask's padding base rather than read sequence. The comparison with the read can therefore only cover the read part.
- **Wording.** Strings such as `TCCTCCGTTGTTGT` are **over-represented sequence**, about 1700 times the Markov expectation. "Repeat-like motif" is a description only. A repeat family would need reference coordinates or repeat annotation.

**D6. Positional audit: does coherence add to match count? (measured)**

Truth keys vs unsupported keys (no truth line on either strand) among large-group keys with ≥ 2 matching masks, stratified by matching-mask count and longest shared prefix (`coherence_stratified.csv`). The chance column is the coherence expected if a key's offsets fell uniformly over its possible range.

| Matching masks | Longest prefix | Truth: coherent / keys (share) | Unsupported: share | Chance |
|---|---|---|---|---|
| 2 | 14-17 | 5/20 (0.25) | 0.102 of 89,240 | 0.03 |
| 2 | 18-23 | 10/17 (0.59) | 0.178 of 17,324 | 0.07 |
| 3 | 18-23 | 11/17 (0.65) | 0.071 of 4,139 | 0.00 |
| 4 | 18-23 | 18/33 (0.55) | 0.032 of 802 | 0.00 |
| 5-9 | 18-23 | 150/208 (0.72) | 0.187 of 155 | 0.00 |
| 5-9 | 24-32 | 165/211 (0.78) | 0.283 of 60 | 0.00 |
| ≥ 10 | 24-32 | 1045/1342 (0.78) | 1 of 1 | 0.00 |

- **Within strata.** In every stratum with at least 10 truth keys, truth keys are more often coherent (the one exception, 2 matching masks with a 24-32 base prefix, has a single truth key). The truth counts per stratum are small (14-33) below 5 matching masks, and the intervals are wide.
- **The classes barely overlap in match count.** Unsupported keys almost never reach 5 matching masks (216 of 131,664). Truth keys mostly have 10 or more.
- **Unsupported keys are above chance.** Their coherence exceeds the uniform-offset chance level (0.10-0.23 vs 0.03-0.07 at 2 matching masks), so some unsupported pairs carry structured positional evidence. Shared repeat copies or tandem structure would do this; it is not identified here.
- **Added information, overall (5-fold cross-validated logistic models).** Among 133,814 keys with ≥ 2 matching masks (2,150 truth), match count, longest prefix and both read lengths already give AUROC 0.993 and AUPRC 0.962. Adding coherence gives 0.993 and 0.969.
- **Where the classes overlap** (2-9 matching masks: 584 truth, 131,663 unsupported), coherence raises AUPRC from 0.754 to 0.803. This is one cross-validation split, with no interval.
- **Within truth pairs with a supported chain:** coherence falls slightly with overlap length (0.83 in the shortest quartile, 0.74 in the longest; drift of offsets over longer spans is the likely reason). It is flat with match count above 4 (0.65 at 2-4 matching masks, 0.77-0.81 above).
- **Reading.** Offset coherence carries information that the match count does not, but on this data set most of the separation is already made by the match count. Its added value is concentrated where the classes overlap in match count, and is modest there. Seed 1 only.

**Not done (new runs; awaiting a decision):**
- the composition null simulation (D2);
- other mask seeds.

## Addendum 2 (12 Dec 2026, after Supplementary Section B was read; version 3)

**D7. How the P. falciparum reads and truth were made.** Source: Greenberg et al. 2023, Supplementary Section B, read in full from the PDF the user supplied [text].
- **Building the truth.** minimap2 **version 2.17** found all overlapping read pairs "with mapping quality 60". The read set was then **pruned to 2000 reads by keeping reads with degree ≥ 40** in that overlap graph. The text says the remaining reads "had between 5 and 20 overlaps among the 2000", and that minimap2 generated the ground truth.
- **Selection of the NCTC reads.** Reads were picked so that each had at least 5 Daligner overlaps, with truth θ = 0.2; preprocessing came from the Spectral Jaccard Similarity paper.

**Consequences.**
- **Not a random sample.** The 2000 reads are a degree-selected subset of the run, not a random sample of the genome, so the uniform-coverage estimate of D3 does not apply. Selecting reads with ≥ 40 overlaps favours deeply covered or repeat-containing regions (interpretation).
- **The file disagrees with the stated 5-20 overlaps.** Measured on the file as supplied, counting distinct partners on any line:
  - median 9 partners per read (5th percentile 2, 95th 36, maximum 76);
  - 65.3% of reads have 5-20 partners, 392 reads fewer than 5 and 301 more than 20;
  - 6,220 lines pair a read with its own reverse complement.
  
  So the file does not match the stated 5-20 under this count. Whether the MAPQ 60 filter was applied to the file itself is not stated.
- **Different minimap2 versions.** The truth came from minimap2 2.17. Our checks used 2.31.
- **Status of the D3 question.** The excess of recorded pairs over a uniform model is expected from degree-selected reads. The exact rule that produced the file is still not fully determined.
