#!/usr/bin/env python3
"""Batch 40: summaries of the sketch-speed timings on dedicated Aqua nodes (hpc/job_speed.sh).

  python3 evaluation/summarize_batch40.py evaluation/results/batch40

Reads timing_full_r{1,2,3}.csv (one repeat per job: ref, fast, bitmap, sa at 100 and 500 masks, Mash k=12, minimap2 ava-pb, 41 NCTC
sets, one thread) and machine_full{1,2,3}.txt from that folder, and writes:
  timing_full_raw.csv       all rows, with the node and a stall flag (wall time > 1.5 x CPU time + 1 s: the process waited, as a
                            rule on the shared file system, so the wall time is not compute)
  timing_perset_median.csv  per data set and method, the median over the three repeats (wall and CPU)
  timing_summary.csv        per method, the median over data sets of those medians, with quartiles and peak memory
  speedups.csv              per data set, reference time / implementation time from the per-set medians; median, min, max
  vs_baselines.csv          number of data sets where bitmap or sa is faster than Mash (same sketch size) and than minimap2,
                            by wall time and by CPU time, from the per-set medians
The crossover and scaling files of the same run are summarised by evaluation/summarize_batch39.py on this folder.
"""
import os
import re
import sys

import pandas as pd


def method(m):
    g = re.search(r"\((\w+)\)", m)
    if m.startswith("LexicHash") and g:
        return g.group(1)
    return "mash" if m.lower().startswith("mash") else ("minimap2" if "minimap2" in m else m)


def node(folder, r):
    for line in open(os.path.join(folder, "machine_full%d.txt" % r)):
        if line.startswith("host:"):
            return line.split()[1]
    return "?"


def main(folder):
    p = lambda f: os.path.join(folder, f)
    d = pd.concat([pd.read_csv(p("timing_full_r%d.csv" % r)).assign(rep=r, node=node(folder, r)) for r in (1, 2, 3)], ignore_index=True)
    d["m"] = d.method.map(method)
    d["stall"] = d.wall_s > 1.5 * d.cpu_s + 1.0
    d.to_csv(p("timing_full_raw.csv"), index=False)
    ps = d.groupby(["dataset", "m", "n_hash"])[["wall_s", "cpu_s", "maxrss_mb"]].median().reset_index()
    ps.to_csv(p("timing_perset_median.csv"), index=False)
    q = lambda f: (lambda x: x.quantile(f))
    ps.groupby(["m", "n_hash"]).agg(wall_median=("wall_s", "median"), wall_q1=("wall_s", q(.25)), wall_q3=("wall_s", q(.75)),
                                     cpu_median=("cpu_s", "median"), rss_median_mb=("maxrss_mb", "median")).round(3).reset_index() \
        .to_csv(p("timing_summary.csv"), index=False)
    mm = ps[ps.m == "minimap2"].set_index("dataset")
    su, vs = [], []
    for H in (100, 500):
        g = ps[ps.n_hash == H].pivot(index="dataset", columns="m", values="wall_s")
        gc = ps[ps.n_hash == H].pivot(index="dataset", columns="m", values="cpu_s")
        for imp in ("fast", "bitmap", "sa"):
            s, sc = g["ref"] / g[imp], gc["ref"] / gc[imp]
            su.append(dict(masks=H, impl=imp, wall_median=s.median(), wall_min=s.min(), wall_max=s.max(),
                           cpu_median=sc.median(), cpu_min=sc.min(), cpu_max=sc.max()))
        for imp in ("bitmap", "sa"):
            vs.append(dict(masks=H, impl=imp, n=len(g),
                           wall_faster_than_mash=int((g[imp] < g["mash"]).sum()),
                           wall_faster_than_minimap2=int((g[imp] < mm.wall_s.reindex(g.index)).sum()),
                           cpu_faster_than_mash=int((gc[imp] < gc["mash"]).sum()),
                           cpu_faster_than_minimap2=int((gc[imp] < mm.cpu_s.reindex(g.index)).sum())))
    pd.DataFrame(su).round(2).to_csv(p("speedups.csv"), index=False)
    pd.DataFrame(vs).to_csv(p("vs_baselines.csv"), index=False)
    print("stalled rows: %d of %d" % (int(d.stall.sum()), len(d)))


if __name__ == "__main__":
    main(sys.argv[1])
