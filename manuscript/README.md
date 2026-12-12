# LaTeX draft of the manuscript (8 Dec 2026)

`main.tex` + `references.bib` + `figures/` build `main.pdf` (`latexmk -pdf main.tex`; pdfLaTeX, natbib, unsrtnat).

- Source: the manuscript doc (Claude Docs) at revision 32. Every number is copied from it; the doc stays the master copy, so a
  change made there must be repeated here (or the authors move to editing this file only).
- Additions not in the doc: a Methods paragraph "Mechanism of the error-type gap" (batch 37), a fourth score (count of y >= 14) in the
  score list, a Related-work section drafted only from the eight papers read in full (reading-notes doc), and the bibliography.
- Figures are copies of `evaluation/results/figures/*.png` (draft labels, to be revised with the authors).
- Red `[FLAG: ...]` marks are open items; hide them with the `\renewcommand{\flag}` line at the top.
- Every DOI in `references.bib` was resolved on Crossref (title, authors and year compared; none retracted). Not checked: the Zenodo
  record of the Nanopore reads (no Crossref record), the PacBio HiFi data set (no DOI or URL yet), a journal version of the Spectral
  Jaccard Similarity preprint. BLEND, FEDRANN and DeepMinimizer are in the .bib but not cited: only their records were read.

Open flags: working title; author order and affiliations; NCTC 3000 citation and truth repository; machine and CPU of the timings;
genome accessions; the original MinHash row, Nanopore homopolymer result and 41-set tolerant-match result (cluster jobs);
figure labels; merge of branches and upstream licence before the repository is public.
