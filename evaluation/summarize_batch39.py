#!/usr/bin/env python3
"""Batch 39: summaries of the sketch-scaling benchmark and of the bitmap / suffix-array crossover on the 41 NCTC sets.

  python3 evaluation/summarize_batch39.py evaluation/results/batch39

Reads scaling_timing_r{1,2,3}.csv (evaluation/bench_sketch_scaling.cpp) and crossover_r{1,2,3}.csv
(evaluation/time_sketch_impls.py --impl bitmap sa --n-hash 100 200 300 400 500 --skip-baselines) from that folder; writes
scaling_median.csv, scaling_slopes.csv, scaling_crossover.csv, crossover_nctc41_raw.csv, crossover_nctc41_perset.csv and
crossover_nctc41_summary.csv there.
  - scaling_slopes: least-squares slope of log(time) on log(read length), per read kind and implementation, from the median of the
    three repeats (search time per mask; index build time per read for bitmap and sa).
  - scaling_crossover: masks per read above which sa (build + search) is cheaper than bitmap (build + search), per kind and length.
  - crossover_nctc41_perset: per set, a straight line of the program's own "Sketching took" time against the number of masks for
    each implementation (median of three repeats), and the number of masks where the two lines cross.
"""
import os
import sys

import numpy as np
import pandas as pd


def main(folder):
    p = lambda f: os.path.join(folder, f)
    d = pd.concat([pd.read_csv(p("scaling_timing_r%d.csv" % r)).assign(rep=r) for r in (1, 2, 3)])
    med = d.groupby(["kind", "n", "impl"])[["build_s_per_read", "search_s_per_mask"]].median().reset_index()
    med.to_csv(p("scaling_median.csv"), index=False)
    rows = []
    for (k, im), g in med.groupby(["kind", "impl"]):
        g = g.sort_values("n")
        rows.append(dict(kind=k, impl=im, n_range="%d-%d" % (g.n.min(), g.n.max()),
                         slope_search=round(np.polyfit(np.log(g.n), np.log(g.search_s_per_mask), 1)[0], 2),
                         slope_build=round(np.polyfit(np.log(g.n), np.log(g.build_s_per_read), 1)[0], 2) if im in ("bitmap", "sa") else np.nan,
                         search_us_per_mask_at_max_n=round(g.search_s_per_mask.iloc[-1] * 1e6, 2),
                         build_ms_per_read_at_max_n=round(g.build_s_per_read.iloc[-1] * 1e3, 3)))
    pd.DataFrame(rows).to_csv(p("scaling_slopes.csv"), index=False)
    b = med.pivot_table(index=["kind", "n"], columns="impl", values="build_s_per_read")
    s = med.pivot_table(index=["kind", "n"], columns="impl", values="search_s_per_mask")
    pd.DataFrame({"sa_build_ms": b.sa * 1e3, "bitmap_build_ms": b.bitmap * 1e3,
                  "crossover_masks": (b.sa - b.bitmap) / (s.bitmap - s.sa)}).round(2).to_csv(p("scaling_crossover.csv"))

    c = pd.concat([pd.read_csv(p("crossover_r%d.csv" % r)).assign(rep=r) for r in (1, 2, 3)])
    c["impl"] = c.method.str.extract(r"\((\w+)\)")
    c.to_csv(p("crossover_nctc41_raw.csv"), index=False)
    m = c.groupby(["dataset", "impl", "n_hash"])[["wall_s", "sketch_ms", "maxrss_mb"]].median().reset_index()
    w = m.pivot_table(index=["dataset", "n_hash"], columns="impl", values=["wall_s", "sketch_ms"])
    w.columns = ["%s_%s" % (a, b) for a, b in w.columns]
    w = w.reset_index()
    w["sa_faster_wall"] = w.wall_s_sa < w.wall_s_bitmap
    w.groupby("n_hash").agg(bitmap_wall_median=("wall_s_bitmap", "median"), sa_wall_median=("wall_s_sa", "median"),
                            bitmap_sketch_ms_median=("sketch_ms_bitmap", "median"), sa_sketch_ms_median=("sketch_ms_sa", "median"),
                            sets_sa_faster=("sa_faster_wall", "sum")).round(3).to_csv(p("crossover_nctc41_summary.csv"))
    rows = []
    for ds, g in m.groupby("dataset"):
        fit = {im: np.polyfit(gg.n_hash, gg.sketch_ms, 1) for im, gg in g.groupby("impl")}
        rows.append(dict(dataset=ds, bitmap_ms_per_mask=fit["bitmap"][0], sa_ms_per_mask=fit["sa"][0], bitmap_fixed_ms=fit["bitmap"][1],
                         sa_fixed_ms=fit["sa"][1],
                         crossover_masks=(fit["sa"][1] - fit["bitmap"][1]) / (fit["bitmap"][0] - fit["sa"][0])))
    pd.DataFrame(rows).round(3).to_csv(p("crossover_nctc41_perset.csv"), index=False)


if __name__ == "__main__":
    main(sys.argv[1])
