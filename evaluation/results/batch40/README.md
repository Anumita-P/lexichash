# Batch 40 - sketch-speed timings on dedicated Aqua nodes (9 Dec 2026)

Four jobs of `hpc/job_speed.sh` (code commit f9b65b7), each on a whole node (40 cores reserved, every program on one thread), all
Intel Xeon Gold 6248 at 2.5 GHz: `speed_short` and `speed_full3` on cn227, `speed_full1` on cn267, `speed_full2` on cn011
(`machine_*.txt`: lscpu, g++ 13.3.0, Python 3.12.7, Mash 2.3, minimap2 2.31-r1302 official binaries). Error logs empty.
`unit_test.txt`: 84,000 pairs, ALL PASS on the node.

- `timing_full_r{1,2,3}.csv`: the batch 38 table, one repeat per job (41 NCTC sets; ref, fast, bitmap, sa at 100 and 500 masks;
  Mash k=12 sketch + dist at 100 and 500 hashes; minimap2 ava-pb). Summarised by `evaluation/summarize_batch40.py`:
  `timing_full_raw.csv` (with node and stall flag), `timing_perset_median.csv`, `timing_summary.csv`, `speedups.csv`,
  `vs_baselines.csv`. 6 of 1,353 rows are file-system stalls (wall time > 1.5 x CPU time + 1 s; all on NCTC1080 or NCTC204);
  per-set medians over the three repeats absorb them except bitmap on NCTC1080 at 100 masks (stalled in 2 of 3), which is why
  wall and CPU counts differ there. Node cn011 ran about 25 % faster than the other two; speed-ups are within a node.
- `crossover_r{1,2,3}.csv`, `scaling_timing_r{1,2,3}.csv`, `scaling_stats.csv`, `scaling_r*.log`: the batch 39 crossover and
  scaling runs, summarised by `evaluation/summarize_batch39.py` (same files as in batch 39).
