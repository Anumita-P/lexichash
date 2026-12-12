# Batch 47: composition null for the P. falciparum large groups (12 Dec 2026)

This batch tests the mechanism proposed in batch 46: whether reads with the same base composition but no genome structure reproduce the large prefix groups. The retrieval algorithm and all thresholds are unchanged.

**Null model.**
- An order-3 Markov chain fitted on the 2000 real reads (forward strands; 4-mer counts in `counts4.txt`).
- Three independent replicates of 2000 reads each, generated with the real read lengths in the same order (`markov_reads.c`, seeds 1-3).

**Pipeline.** The same as batch 46 throughout:
- the seed-1 masks (loaded from the batch-46 mask file);
- the same sketch binary and settings, including reverse complements;
- level 14, with large groups of ≥ 10 rows.

**Files.**
- `../../pf_groups/markov_reads.c`
- `../../pf_groups/pf_groups_analysis.py` (`run_sketch`, `level_groups`, `group_summary`)
- `null_summary.csv`, `real_groups_in_null.csv`, `per_mask_volume.csv`
- `batch47_48.ipynb`: the cells, shared with batch 48

The interpretation follows the reviewer's caution: an order-3 Markov null removes long-range structure. A mismatch can therefore come from repeats, local composition variation or other dependencies, not only from a fault in the model.

## Measured

| | real reads | null 1 | null 2 | null 3 |
|---|---|---|---|---|
| large groups | 3,126 | 4,235 | 4,124 | 4,144 |
| sightings in large groups | 660,944 | 602,816 | 596,615 | 588,952 |
| group rows: median / 90th pct / max | 13 / 25 / 220 | 13 / 23 / 140 | 13 / 23 / 111 | 13 / 23 / 139 |
| groups with ≥ 25 / ≥ 50 / ≥ 100 rows | 329 / 58 / 14 | 359 / 49 / 1 | 354 / 44 / 1 | 349 / 44 / 1 |
| share of volume in the 5 heaviest masks | 0.238 | 0.192 | 0.184 | 0.194 |
| masks with any large group | 384 | 401 | 398 | 401 |
| Spearman: per-mask volume vs A/T preferences in first 14 | 0.42 | 0.56 | 0.56 | 0.59 |

Median large-group sightings per mask, by the number of A/T preferences among a mask's first 14 positions:

| A/T preferences | real | null 1 | null 2 | null 3 |
|---|---|---|---|---|
| 0-5 | 66 | 50 | 45 | 45 |
| 6-7 | 128 | 174 | 144 | 172 |
| 8-9 | 341 | 635 | 612 | 571 |
| 10-14 | 1,864 | 2,895 | 2,921 | 2,607 |

Small groups (2-9 rows) for comparison: 194,588 in the real reads against about 210,000 in each null, with 541,966 and about 643,000 sightings.

**Per-mask pattern.**
- Spearman correlation of per-mask large-group volume: real vs each null 0.79. Between nulls, 0.94.
- The same (mask, 14-mer) large group appears in the real reads and in a given null for 1,714 / 1,676 / 1,665 of the 3,126 real groups.

**Which real groups the null reproduces.** A real group counts as reproduced if any null replicate has a large group with the same mask and 14-mer. Labels are from batch 46:

| batch-46 label | real groups | sightings | groups in any null | their sightings | groups in all three |
|---|---|---|---|---|---|
| expected by composition | 2,808 | 469,349 | 0.749 | 0.897 | 0.429 |
| unexplained | 229 | 120,195 | 0.162 | 0.845 | 0.070 |
| over-represented, not aligned | 75 | 68,821 | 0.013 | 0.029 | 0 |
| low complexity | 7 | 1,584 | 0 | 0 | 0 |
| recorded overlap | 6 | 367 | 0 | 0 | 0 |
| all | 3,126 | 660,944 | 0.685 | 0.794 | — |

Obs/exp ratio of the 14-mer: median 1.03 for real groups found in a null, 2.1 for real groups found in none.

## Interpretation (not measured)

- **What the null reproduces.**
  - The total volume of large-group sightings: within 9-11% of the real reads.
  - The typical group size.
  - Most of the mask dependence: per-mask volume correlates at 0.79, and volume rises steeply with A/T-preferring masks, more steeply in the null than in the real reads.
  - The specific (mask, 14-mer) groups that carry most of the sightings.

  This supports, under this null, that the composition-mask interaction alone produces the bulk of the large-group workload. It is a demonstration within one model, not a complete account of the genome.
- **What it does not reproduce.**
  - The heaviest groups: 14 real groups have ≥ 100 rows against 1 per null.
  - The higher concentration in a few masks.
  - The over-represented strings: 1.3% of those groups appear in any null. That 69k-sighting class is about the size of the real reads' excess over the null (58-72k). *[Corrected in Addendum 2.]*
  - The real reads also have fewer large groups (3,126 vs about 4,170) but more sightings per group in the tail.
  
  These departures are what repeats or local composition variation would add. The null cannot say which.
- **Against the reviewer's table:** the null reproduces group volumes and most of the mask skew, but not the tail. The seed results are in batch 48.

## Limits

- One fitted null order (3). Error-containing reads were used for the fit.
- Real-read errors are not modelled separately.
- Three replicates.
- Group identity is matched by exact (mask, 14-mer).

## Addendum 1 (13 Dec 2026): what the residual is (see batch 49)

**Residual groups at read-through junctions.** Reference mapping (batch 49) places 30 seed-1 large groups at read-through junctions. These are reads with inverted duplicates of one locus, and the junction string is absent from 3D7. Those groups hold 56,265 sightings. All 30 are in the over-represented class, and none appears in any null replicate. This accounts for most of the over-represented class (68.8k) and is close to the real-vs-null excess (58-72k). *[Corrected in Addendum 2.]*

**The heaviest real groups.** Of the 14 real groups with ≥ 100 rows:
- 12 are dispersed collisions at 89-159 genomic loci and are present in the null;
- 2 are junction artefacts.

**Revised reading of what the null misses:**
- mainly a sequencing-library artefact (hairpin read-through), not genomic repeats; *[Corrected in Addendum 2.]*
- 3 of the 75 over-represented groups show members at several loci with shared sequence beyond the prefix.

## Addendum 2 (13 Dec 2026): corrected accounting of what the null misses

This corrects three statements above, each marked *[Corrected in Addendum 2]*. The original text stays as written.

**What was wrong.** Comparing the junction groups' 56k sightings with the 58-72k gap in total sightings between real reads and nulls is not an accounting. That gap is a difference of two totals. The real reads also lack groups that the nulls form, so the gap understates what the null fails to reproduce.

**The accounting by group (seed 1).** 136,199 of the 660,944 sightings in large groups (20.6%) are in groups that appear in no null replicate. Matching is exact on (mask, 14-mer), as above. By batch-46 label and junction share (batch 49):

| absent from all nulls | groups | sightings | share of the 136,199 |
|---|---|---|---|
| junction groups (all labelled over-represented) | 30 | 56,265 | 41.3% |
| composition | 706 | 48,167 | 35.4% |
| unexplained | 192 | 18,645 | 13.7% |
| over-represented, not at a junction | 44 | 10,543 | 7.7% |
| low complexity, mixed, recorded overlap | 14 | 2,579 | 1.9% |

Table: `b47_absent_from_null_accounting.csv`. All 30 junction groups are absent from the nulls.

**Corrected reading.**
- Junction groups are the largest single part of what the null misses, about two fifths. They are not "most" of it.
- Composition-labelled groups the null did not form make up about a third. Unexplained groups make up about a seventh.
- "Read-through" here means forward/reverse read-through junctions. That is a read holding an inverted duplicate of one locus. Calling it a hairpin-adapter read-through, or "a library artefact", waits on checking the junction string against a published PacBio adapter sequence. That check has not been done.
