# Batch 42: Mash and minimap2 on the real E. coli reads

All 12 real-read sets (HiFi and Nanopore; windows w1-w3 and held-out h_w1-h_w3), each as sequenced (`mixed`) and with every read
turned to the forward strand (`fwd`). Run with the official binaries (minimap2 2.31 x64-linux, Mash 2.3 Linux64; same sha256 as
hpc/setup_speed_tools.sh) on a shared two-core virtual machine, one thread, by `run_baselines.sh` (calls
evaluation/baseline_minimap2.py and evaluation/baseline_mash.py per set). No cluster needed.

- `runs/`: one CSV per tool, set and version (48 files), every pool and score.
- `lexichash_summaries/`: the LexicHash per-set summaries these are compared with (from the Aqua run of hpc/job_real.sh,
  pulled 9 Dec; mask seeds 1-3, 500 masks).
- `summary.md`, `baselines_all_pairs_long.csv`: written by `python3 evaluation/real_baselines_summary.py --runs
  evaluation/results/batch42/runs --lexichash evaluation/results/batch42/lexichash_summaries --out evaluation/results/batch42/summary.md`.

Comparison: all pairs, theta >= 0.2, reads as sequenced; minimap2 keeps both strands, Mash uses canonical k-mers (its default),
LexicHash is strand-aware. Run times are indicative only (shared machine).
