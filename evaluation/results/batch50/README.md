# Batch 50 (13 Dec 2026): self lines and both-strand truth pairs, P. falciparum

From existing data only: the truth file, batch-49 read-to-3D7 mapping (`reads_vs_3d7.paf`), and the two evaluation codes. No new sketching and no new download.

"Duplicated read" = a read with two opposite-strand alignments to one 3D7 chromosome overlapping by > 500 bp on the reference (batch 49's inverted duplicate). 1,069 of 2,000 reads.

## Self lines in the truth file (measured)

- 6,220 lines with i = j, involving 1,342 reads: 4,457 on '+', 1,763 on '−'. Median 2 lines per read, max 413.
- Self alignment length: median 3,178 bp (10th-90th percentile 233-18,986). Median 13.7% of read length.
- At θ ≥ 0.2: 1,663 lines, 1,039 distinct (read, strand) keys, 911 reads (771 '−', 268 '+').
- 1,058 of the 1,069 duplicated reads have self lines.
- For duplicated reads, the longest self alignment tracks the duplicated span on the reference: Spearman 0.886. The median ratio is 2.08, as expected when a read aligns to its own reverse complement across both arms of an inverted duplicate.
- 284 self-line reads have no detected duplicate. 11 are unmapped. 8 have opposite-strand alignments at one locus overlapping ≤ 500 bp. The other 265 are not explained by the mapping. Their self alignments are shorter (median 1,957 bp vs 5,462 bp).

## Truth pairs on both strands (measured, θ ≥ 0.2, i ≠ j)

| truth pairs | n | ≥ 1 duplicated read | both duplicated |
|---|---|---|---|
| true on both strands | 393 | 100% | 56.7% |
| true on one strand | 2,782 | 54.3% | 19.4% |
| two reads at random | — | 78.3% | 28.6% |

Every both-strand truth pair involves a duplicated read. A read holding both orientations of a locus overlaps its neighbour in both orientations, so this is expected. The 393 pairs are the difference between 3,568 truth keys and 3,175 truth pairs.

## Duplicated vs other reads, within the 2,000 (descriptive)

| | median length | median partners (any line) | median truth partners | mean self lines |
|---|---|---|---|---|
| duplicated (1,069) | 33,546 | 7 | 2 | 3.46 |
| other (931) | 20,356 | 12 | 3 | 2.70 |

Duplicated reads are longer and have fewer partners. This describes the selected reads only. Whether the supplement's degree ≥ 40 pruning favoured such reads needs the unpruned run, which was not downloaded (not approved).

## How each evaluation treats self lines (read from code)

- `evaluation/lh_eval.py` (`load_true_pairs`) skips i = j. Our numbers use 3,568 truth keys.
- The original `LexicHash/utils/metric_utils.py`: `get_gt_df` filters on θ only. `get_overlaps` sorts (i, i) into a key and keeps it. So the authors' evaluation counts the 1,039 self keys as positives.
- Neither method can predict them. `LexicHash.py` emits a pair only if `_i2 > _i1`, and `MinHash.py` only if `_i1 < _i2`.
- Consequence for the authors' P. falciparum curves (from the code, not rerun): 1,039 of 4,607 positives (22.6%) can never be found, so recall tops out at 0.774 for every method.
- Whether the published figures were made with this code path, and how the minimap2 baseline was scored, was not checked.
- The NCTC1080 truth file has no self lines.

## Implications (interpretation)

- Comparisons of our P. falciparum recall or AUPRC with the paper's numbers must say which truth set was used. The two differ by 1,039 unreachable keys.
- The 393 both-strand pairs and the 1,069 duplicated reads mean the strand of a P. falciparum truth key is often not a property of the genome locus. Strand-specific analyses on this dataset (batch 46's "other-strand evidence → ambiguous") inherit that.
- Nothing here changes retrieval or thresholds.

## Limits

- "Duplicated" rests on the batch-49 mapping (MAPQ and overlap thresholds as stated there). 265 self-line reads remain unexplained.
- The read table and the partner counts are within the pruned 2,000-read set.

## Files

- `read_table.csv`: per read, duplicated flag, length, partners, truth partners, self lines.
- `batch50_self_pairs.py`: the cells.
