# Sequence-level examples (batch 46, P. falciparum, seed-1 masks, level 14)

Windows are 64 bases of the row (read or its reverse complement) starting 16 bases before the selected position; the selected 32-mer is in upper case, flanks in lower case. sdust = Morgulis et al. score of the window; tandem = best self-match at period 1-6.

## composition: largest group of this label

- mask 321 (preferred bases A/T at 7 of the first 14 positions); shared 14-mer `AGGAGAAAAAAAAA`; mask preferred string `AGGAGAAAAGGCAC`
- 171 rows from 156 reads; 14520 sightings; the 14-mer occurs 237 times in all rows (order-3 Markov expectation 123.4, ratio 1.92)
- sightings by category: composition 13734, low_complexity 673, recorded_overlap 92, ambiguous 21

    row 22 (read 22) pos 9526: tatatttaattttaagAGGAGAAAAAAAAACAATAATATATTATAATAaatggattttcatttt  sdust 1.8 tandem 0.54
    row 74 (read 74) pos 11612: aattctgaccagtgaaAGGAGAAAAAAAAAAAAAAAGATTATAAAAGAcaaatatctttccaca  sdust 2.5 tandem 0.52

## composition: random group of this label

- mask 323 (preferred bases A/T at 9 of the first 14 positions); shared 14-mer `AATGTTGAAAAATT`; mask preferred string `AATGTTGACCTTAG`
- 10 rows from 10 reads; 45 sightings; the 14-mer occurs 18 times in all rows (order-3 Markov expectation 25.4, ratio 0.71)
- sightings by category: composition 42, recorded_overlap 3

    row 295 (read 295) pos 16999: agccttaacatgtgtgAATGTTGAAAAATTCGCCGACGTCAAGGAAAAaaagagaagactaaat  sdust 1.0 tandem 0.35
    row 336 (read 336) pos 19865: tattataaggaaaaaaAATGTTGAAAAATTAAATAATATCAAAAAAGAatggtgggaaaaaaaa  sdust 3.6 tandem 0.56

## unexplained: largest group of this label

- mask 92 (preferred bases A/T at 10 of the first 14 positions); shared 14-mer `TTTTGTTTGTTTTT`; mask preferred string `TTTTGTTTGTTGGA`
- 203 rows from 192 reads; 20492 sightings; the 14-mer occurs 422 times in all rows (order-3 Markov expectation 61.9, ratio 6.82)
- sightings by category: unexplained 17254, low_complexity 3093, recorded_overlap 112, ambiguous 33

    row 21 (read 21) pos 25958: ataggaggctcagtgaTTTTGTTTGTTTTTTTTTGACTTTTTTTTTTTttttttattttttttt  sdust 8.3 tandem 0.63
    row 32 (read 32) pos 10097: ttattattgtttttttTTTTGTTTGTTTTTTTTATTTTTTTTCGTTTTttttttgattattctt  sdust 7.8 tandem 0.74

## unexplained: random group of this label

- mask 407 (preferred bases A/T at 8 of the first 14 positions); shared 14-mer `ACATACACATAAAT`; mask preferred string `ACATACACTTGGTC`
- 10 rows from 10 reads; 45 sightings; the 14-mer occurs 11 times in all rows (order-3 Markov expectation 3.5, ratio 3.16)
- sightings by category: unexplained 45

    row 478 (read 478) pos 32721: tacatacatgaaacagACATACACATAAATAACTAAATAAATAAATAAtaaataaatatatata  sdust 2.9 tandem 0.77
    row 1356 (read 1356) pos 14887: caatgagcataatacaACATACACATAAATTAATTCAATAAACAATGTaaataataatgataat  sdust 2.1 tandem 0.42

## repeat_unaligned: largest group of this label

- mask 254 (preferred bases A/T at 5 of the first 14 positions); shared 14-mer `TCCTCCGTTGTTGT`; mask preferred string `TCCTCCGAGCAAGC`
- 220 rows from 220 reads; 24090 sightings; the 14-mer occurs 282 times in all rows (order-3 Markov expectation 0.2, ratio 1722.00)
- sightings by category: repeat_unaligned 23971, recorded_overlap 95, ambiguous 24

    row 2007 (rc of read 7) pos 4972: tctctcttttccctccTCCTCCGTTGTTGTTGTTGAGAGAGATATTTAtactatttatttattt  sdust 1.3 tandem 0.50
    row 2010 (rc of read 10) pos 7542: atcttctcttttcctcTCCTCCGTTGTTGTTGTTGAGGAGATTGAATTgctgcatgtatctaat  sdust 0.9 tandem 0.46

## repeat_unaligned: random group of this label

- mask 26 (preferred bases A/T at 6 of the first 14 positions); shared 14-mer `CTTCCGTTGTTGTT`; mask preferred string `CTTCCGGAAGAGAG`
- 18 rows from 18 reads; 153 sightings; the 14-mer occurs 38 times in all rows (order-3 Markov expectation 0.3, ratio 127.98)
- sightings by category: repeat_unaligned 151, ambiguous 2

    row 2185 (rc of read 185) pos 15735: ctctcttttccttctcCTTCCGTTGTTGTTGTTGGAGAGGAGATATATttaaaaataacaaatt  sdust 0.9 tandem 0.50
    row 2238 (rc of read 238) pos 9540: tcttttccttctcctcCTTCCGTTGTTGTTGTTGAGAGAGATTATTGTtatcatcatctatttt  sdust 1.1 tandem 0.57

## low_complexity: largest group of this label

- mask 373 (preferred bases A/T at 3 of the first 14 positions); shared 14-mer `GGGGGAGGGGGGGG`; mask preferred string `GGGGGAGGGCACTC`
- 37 rows from 37 reads; 666 sightings; the 14-mer occurs 355 times in all rows (order-3 Markov expectation 0.5, ratio 689.24)
- sightings by category: low_complexity 388, repeat_unaligned 274, recorded_overlap 3, ambiguous 1

    row 105 (read 105) pos 21392: ggggggggggggggggGGGGGAGGGGGGGGGGGGGGGGGGGGGGGGGGgggggggggggggggg  sdust 28.0 tandem 0.97
    row 161 (read 161) pos 18: aaaaagggaagaaaaaGGGGGAGGGGGGGGGAAAAATTTATTTTTTTTtttccccaaattaaaa  sdust 3.0 tandem 0.76

## low_complexity: random group of this label

- mask 322 (preferred bases A/T at 5 of the first 14 positions); shared 14-mer `TTCCCCCCTTTTTT`; mask preferred string `TTCCCGCATCCGGT`
- 14 rows from 14 reads; 91 sightings; the 14-mer occurs 78 times in all rows (order-3 Markov expectation 24.1, ratio 3.23)
- sightings by category: low_complexity 46, unexplained 45

    row 299 (read 299) pos 7423: tttttttttatagtttTTCCCCCCTTTTTTTTGTAATATACAATACAGattgatgatatgatat  sdust 2.6 tandem 0.55
    row 410 (read 410) pos 24721: acaaaaataaatttttTTCCCCCCTTTTTTTTGGAAAACCATCATTTAgactttttcatcaata  sdust 2.3 tandem 0.57

## recorded_overlap: largest group of this label

- mask 126 (preferred bases A/T at 7 of the first 14 positions); shared 14-mer `TAGACTAAAAGGGG`; mask preferred string `TAGACTATCCGTGC`
- 14 rows from 14 reads; 91 sightings; the 14-mer occurs 16 times in all rows (order-3 Markov expectation 0.2, ratio 67.16)
- sightings by category: recorded_overlap 77, repeat_unaligned 14

    row 474 (read 474) pos 2621: acaaggaatcctatagTAGACTAAAAGGGGAACAGCTTCGTTTGCTGGacttgtctatatatca  sdust 0.5 tandem 0.36
    row 1353 (read 1353) pos 18929: aggagaacaaatctctTAGACTAAAAGGGGAAAAGCTTGTTTGATTTCttttttagaaagaata  sdust 1.0 tandem 0.43

## recorded_overlap: random group of this label

- mask 85 (preferred bases A/T at 5 of the first 14 positions); shared 14-mer `GCCAACTCAGTACA`; mask preferred string `GCCAACTGCTCCGT`
- 12 rows from 12 reads; 66 sightings; the 14-mer occurs 21 times in all rows (order-3 Markov expectation 0.0, ratio 1061.89)
- sightings by category: recorded_overlap 50, repeat_unaligned 16

    row 177 (read 177) pos 21787: tatctgcaaaacttcgGCCAACTCAGTACATATTTTAGAATCAGGATTagtttcttttatgttg  sdust 0.5 tandem 0.31
    row 448 (read 448) pos 20764: tctgcaaaaacttcgtGCCAACTCAGTACATAATTGGGCAAGGAGAATcagtataagttaggtt  sdust 0.4 tandem 0.29

## A truth pair: reads 0 and 197, strand -

- read lengths 22592 and 23664; minimap2 chain (default ava-pb): query read 0 1854-21082, target read 197 954-21080, chain score 2530
- 8 of 500 masks match at 14 bases or more:

| mask | shared bases | start in read lo | start in read hi | inside both | distance from chain diagonal (bp) |
|---|---|---|---|---|---|
| 1 | 18 | 13649 | 9300 | yes | 584 |
| 100 | 16 | 10304 | 12623 | yes | 404 |
| 183 | 21 | 10649 | 12270 | yes | 417 |
| 186 | 16 | 18860 | 3524 | yes | 260 |
| 205 | 17 | 10649 | 12274 | yes | 417 |
| 266 | 15 | 13823 | 9122 | yes | 585 |
| 330 | 16 | 10655 | 12269 | yes | 417 |
| 343 | 15 | 8954 | 13990 | yes | 357 |
