# Baselines on the 41 NCTC data sets (batch 34, 7 Dec 2026)

Every baseline is the original software, unmodified:
- **minimap2 2.31-r1302**, built from github.com/lh3/minimap2, presets `-x ava-ont` and `-x ava-pb` (`evaluation/baseline_minimap2.py`).
- **Mash 2.3**, the official Linux release from github.com/marbl/Mash (`mash sketch -i -n`, `mash dist`; `evaluation/baseline_mash.py`).
- **The LexicHash authors' own Python code** (LexicHash and MinHash), github.com/gcgreenberg/LexicHash at commit 39eb919, run through
  their `run_module.py` (`evaluation/run_original.py`). The copy in `LexicHash-main/` of this repository is NOT used: its
  `LexicHash.py` and `utils/metric_utils.py` differ from upstream.
- Our LexicHash: the C++ program of this repository with the five scorers fixed beforehand (`evaluation/scorer_ablation.py`;
  100 masks here, 500 masks from `evaluation/results/nctc41_aqua/runs`), mean over mask seeds 1-3.

Our wrappers only run each tool and read its output; the scores are the tools' own (minimap2: matching bases or the overlap fraction
from the PAF coordinates; Mash: its Jaccard estimate; original code: the score column of its aln file).

Truth and metrics as everywhere in this repository: DALIGNER truth, theta >= 0.2, all C(n, 2) pairs, unscored = 0. The NCTC truth
lists same-strand overlaps only, so every method runs without reverse complements (minimap2: same-strand PAF lines only; Mash: `-n`;
original code: `--no_rc`). With opposite-strand hits counted, minimap2 drops to AUPRC 0.66 on NCTC1080 and Mash (canonical) to 0.69:
those hits are real overlaps that this truth does not list.

| Path | Content |
|---|---|
| `summary.md` | the tables: mean AUPRC/AUROC per method and sketch size, paired differences with bootstrap intervals, run time and memory |
| `summary_long.csv` | one row per data set, method, sketch size and pool |
| `minimap2/`, `mash/`, `original/`, `lexichash_100masks/`, `lexichash_cpp_time/` | per-data-set raw results |

Not yet included: the authors' original MinHash at 100 hash functions, k = 7-16 (Aqua jobs, `hpc/submit_orig.sh`; about 27 CPU-hours).
Run times: one thread on the 2-core sandbox; the authors say their MinHash is a Python implementation that "could be optimized",
so its times are not directly comparable.

Regenerate: `python3 evaluation/baseline_summary.py --minimap2 $R/minimap2 --mash $R/mash --original $R/original
--ours100 $R/lexichash_100masks --ours500 evaluation/results/nctc41_aqua/runs --cpp-time $R/lexichash_cpp_time --out $R/summary`
(`R=evaluation/results/baselines`; add `--original-minhash DIR` when the Aqua results are in).
