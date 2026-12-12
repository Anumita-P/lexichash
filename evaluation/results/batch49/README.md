# Batch 49: reference coordinates for the P. falciparum tail groups (13 Dec 2026)

This is a measurement on existing data. The retrieval code and the batch-46 thresholds are unchanged. Groups are those of the seed-1 masks.

## Sample identity (checked before mapping)

**Run record** (ENA read_run report and NCBI SRA runinfo, queried 13 Dec):

| Field | Value |
|---|---|
| Run | SRR3194822 |
| BioProject | PRJNA313199 |
| SRA study | SRP070952 |
| BioSample | SAMN04516664 (SRS1315102) |
| Experiment | SRX1605403, "PacBio RS II sequencing: Plasmodium_Boreal _200 pM" |
| Organism | *Plasmodium falciparum 3D7* |
| Study title | "Pacific Biosciences genome sequencing and assembly of Plasmodium falciparum 3D7" |
| Centre | PACIFIC BIOSCIENCES |
| Size | 163,482 spots |

- **The paper.** Vembar et al. 2016 (DNA Research 23:339, doi 10.1093/dnares/dsw022; full text via PubMed Central) sequenced the laboratory strain 3D7 on the PacBio RS II. Libraries purified on the Aurora (Boreal Genomics) system were loaded at 200 pM. That matches the experiment title.
- **Which reads.** Our 2000 reads carry spot numbers 24-99,978 of the run.
- **No assembly under the project.** NCBI Assembly has none linked to PRJNA313199.
- **Reference used:** the 3D7 RefSeq reference genome, **GCA_000002765.3 / GCF_000002765.6** (Plasmodium falciparum Genome Sequencing Consortium; 14 chromosomes plus MIT and API; 23,332,839 bp; A+T 0.807). It was downloaded from NCBI, and its MD5 matches the published checksum. Vembar et al. compared their assembly with the equivalent Pf3D7_v3.0.

## Mapping

- **Command.** `minimap2 -x map-pb -c --secondary=yes -N 50 -p 0.5 -t 2 pf3d7.fa pf_reads.fasta`, official minimap2 2.31-r1302.
- **Output.** 5,512 alignments: 3,738 primary, 1,770 secondary, 4 inversion pieces.
- **Coverage of reads.** 1,969 of 2000 reads align. 1,916 have a primary alignment with MAPQ ≥ 20.
- **Projection check.** A forward-read position is carried to the reference by walking the CIGAR. At 14,730 random positions of confidently mapped reads, the read base equals the reference base 93.0% (+ strand) and 93.5% (− strand) of the time. One base off, the rates are 34% and 33%.

## Group records

**Groups examined.**

| Set | Groups |
|---|---|
| all groups with ≥ 100 rows | 14 |
| all over-represented, not aligned | 75 |
| composition groups in all three nulls (random) | 50 |
| composition groups (random) | 50 |
| **total** | **189** (6,006 member rows) |

**What is measured for each member row.**
- The selected position is carried to the forward read. Its centre is projected through every alignment covering it.
- A **confident projection** is a primary alignment with MAPQ ≥ 20.
- **Loci** cluster confident projections within 200 bp.

**What each group record gives** (`group_records.csv`; one line per member in `member_rows.csv`):
- size, the 14-mer, and whether the group is in the composition null;
- occurrences of the 14-mer in the reference (both strands), and the ratio to an order-3 Markov expectation fitted on the reference;
- the share of members confidently projected, and the share with a secondary alignment elsewhere;
- the number of loci and the largest locus share;
- the median identity between loci over the 50 bases after the 14-mer, with each reference window aligned to the 14-mer within 3 bases (chance level for two random reference 50-mers: 0.34);
- the **junction share**: members whose position lies within 300 bp of a read-through junction (defined next).

**Read-through junctions.** A read has one when two of its alignments lie on opposite strands and overlap by more than 500 bp on the reference: an inverted duplicate. The junction is the gap between those two alignments on the read.

**Categories**, applied in this order and not forced. The thresholds are my choices, stated here:

| Category | Rule |
|---|---|
| read-through junction (artefact) | junction share ≥ 0.5 |
| unresolved: mapping ambiguous | under 50% of members confidently projected |
| single locus | largest locus ≥ 80% of confident members |
| multi-copy (similar loci) | ≥ 2 loci with ≥ 2 members, and identity beyond the prefix ≥ 0.7 |
| dispersed loci, no shared sequence beyond the prefix | ≥ 3 loci, identity < 0.5, largest locus < 50% |
| unresolved | anything else |

## Measured

| Set | dispersed loci | read-through junction | multi-copy | single locus | unresolved (ambiguous / other) |
|---|---|---|---|---|---|
| groups ≥ 100 rows (14) | 12 | 2 | 0 | 0 | 0 / 0 |
| over-represented, not aligned (75) | 32 | 30 | 3 | 0 | 2 / 8 |
| composition, in all three nulls (50) | 49 | 0 | 0 | 0 | 1 / 0 |
| composition, random (50) | 48 | 0 | 0 | 0 | 0 / 2 |

Medians by set:

| | ≥ 100 rows | over-represented | composition (nulls) | composition (any) |
|---|---|---|---|---|
| members confidently projected | 0.92 | 0.70 | 0.95 | 0.92 |
| loci | 104 | 6 | 14 | 12 |
| largest locus share | 0.03 | 0.19 | 0.09 | 0.11 |
| identity beyond the prefix | 0.42 | 0.38 | 0.38 | 0.36 |
| 14-mer copies in 3D7 | 89 | 2 | 13 | 8 |
| genome obs/exp (order-3) | 2.45 | 5.3 | 0.87 | 0.89 |
| reads obs/exp (batch 46) | 4.2 | 40 | 0.93 | 1.13 |

**The 14 groups with ≥ 100 rows.** Twelve are dispersed: each member reads a different place in the genome (89-159 loci per group, at most 4 members at one locus), and sequence beyond the shared 14-16 bases is at chance identity (0.40-0.46). Their 14-mers are common in 3D7 (42-1,461 copies) and are A/T-rich or poly-A strings. All twelve also occur in the composition null.

**The two artefact groups.** The other two (`TCCTCCGTTGTTGT`, 220 rows; `GGAGGAAAAGAGAG`, 201 rows) have 0 copies in 3D7. 92-93% of their members sit at read-through junctions. Neither occurs in any null.

**Read-through structure in the data set.**
- The 14-mer `AACAACAACGGAGG` (or its reverse complement) occurs in 244 of the 2000 reads and 0 times in 3D7.
- 96.3% of those reads (235/244) have an inverted duplicate. The motif lies within 300 bp of the junction in 93.6% of them (220/235).
- 1,069 of the 2000 reads (53%) have an inverted duplicate: 47.5% of reads without the exact motif.
- The truth file's 6,220 self lines (a read against its own reverse complement) involve 1,342 reads, including 239 of the 244 motif reads and 1,058 of the 1,069 inverted-duplicate reads.

**Share of the whole workload.** 30 of the 3,126 seed-1 large groups have at least half their members at a junction. They hold 56,265 sightings, 8.5% of the large-group workload. All 30 are batch-46 "over-represented, not aligned", and none occurs in any composition null. A random read position lies within 300 bp of a junction with probability 0.019.

## Interpretation (not measured)

- **The heaviest groups are dispersed collisions, not multi-copy repeats.** Apart from the two artefacts, the groups with ≥ 100 rows are formed by reads from many different genomic places that happen to contain a common A/T-rich string of 14-18 shared bases ranked first by the mask. That is the composition-mask mechanism of batch 47 at its most extreme. No examined group showed members at several loci sharing sequence beyond the prefix, except 3 of the 75 over-represented groups.
- **The over-null excess is mostly a library artefact, not genome structure.** About 56k sightings sit at read-through junctions, which is most of the over-represented class (68.8k) and close to the real-vs-null excess of batch 47 (58-72k). *[Corrected in Addendum 1.]*
  - The junction motif is absent from 3D7 and sits between inverted duplicates of the same locus. That is the signature of the polymerase reading through a SMRTbell hairpin adapter into the reverse strand, in reads that were not split at the adapter. *[Corrected in Addendum 1.]*
  - The adapter sequence itself was not checked against a PacBio source. To my recollection, both artefact 14-mers are pieces of the SMRTbell adapter (one from each strand), but this is memory, not a verified match.
- **The data set itself.** About half the reads look like insert + reverse-complement chimeras. This concerns the data, not LexicHash. It bears on:
  - the truth file's self lines;
  - the "ambiguous" pairs that match on both strands;
  - the supplement's degree ≥ 40 selection. A palindromic read can overlap a neighbour on both strands, which may have favoured such reads (not tested).
- **Against the reviewer's three possibilities:**
  - multi-copy genomic repeats explain almost nothing of the examined tail (3 of 189 groups); *[Corrected in Addendum 1.]*
  - local composition explains the heavy dispersed groups;
  - most of the residual is neither: it is a sequencing-library artefact. *[Corrected in Addendum 1.]*

## Limits

- Seed-1 groups only. The 100 composition groups are random samples.
- Categories rest on stated thresholds: 200 bp loci, MAPQ 20, identity 0.5 / 0.7, junction share 0.5.
- The identity beyond the prefix uses ungapped comparison, so diverged repeat copies with indels would score low. That could miss old repeat families.
- Read-through is inferred from alignment geometry. No subread or adapter annotation of the run was used.
- The adapter identity is unverified.

## Files

- `group_records.csv`, `member_rows.csv`
- `mapping_command.txt` (command and minimap2 version)
- `batch48ext_49.ipynb` (cells)
- `../../pf_groups/pf_groups_analysis.py`: `load_ref_paf`, `project`, `cluster_loci`

The reference and the PAF are not committed (23 MB and 20 MB). They are re-creatable from the command above.

## Addendum 1 (13 Dec 2026): wording corrections

These correct four statements in the interpretation, each marked *[Corrected in Addendum 1]*. The measurements are unchanged.

1. **"Mostly a library artefact" and "close to 58-72k".** The comparison of totals was not an accounting. Batch 47 Addendum 2 gives it group by group. Of the seed-1 sightings in groups that no null forms (136,199, 20.6% of all), the 30 junction groups hold 56,265 (41.3%). Composition-labelled groups hold 48,167 (35.4%) and unexplained groups 18,645 (13.7%). The junction groups are the largest single part of the over-null residual, not most of it.
2. **"Hairpin read-through" and "sequencing-library artefact".** Until the junction strings are matched to a published PacBio adapter sequence, the term is **forward/reverse read-through junction**: a read holding an inverted duplicate of one locus, with a string absent from 3D7 between the copies. The adapter explanation is a hypothesis.
3. **"Multi-copy genomic repeats explain almost nothing."** The finding holds only for the 189 reference-placed groups examined (3 of 189). The 100 composition groups are a random sample, and unsampled groups were not placed.
4. **"Most of the residual is neither."** Replaced by item 1: about two fifths of what the null misses sits at such junctions.
