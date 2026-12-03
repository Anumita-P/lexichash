#!/usr/bin/env python3
"""Summary of the simulated-read reverse-complement test (hpc/job_simulate.sh).

Input folder (--sim-dir) holds, for every simulated data set TAG = <genome>_s<simulation seed>:
  TAG_mixed_summary.csv   scorer_ablation.py summary on the reads as sequenced (both strands)
  TAG_fwd_summary.csv     the same on the same reads turned to the reference strand (single-strand control)
  TAG_truth_summary.json  reads, true pairs, share of true pairs on opposite strands (simulate_reads.py)

Tables (mean over TAGs; AUPRC, theta >= 0.2): per pool, data (mixed / fwd), rc setting and scorer
  maxy = original LexicHash score, expdecay = code default (decay 0.1, top 100), meantop100 = mean of the top 100.
Then the effect of the setting inside each data type (rc_strand_aware - no_rc) with the number of TAGs where it is positive.
Writes <out>.md and <out>_long.csv.
"""
import argparse
import glob
import json
import os

import numpy as np
import pandas as pd

SCORERS = {"maxy": ("maxy", None), "expdecay": ("expdecay", "decay=0.1,top_k=100"), "meantop100": ("meantop", "top_k=100")}
SETTINGS = ["no_rc", "rc_fwd_rows_only", "rc_strand_aware"]


def pick(df, scorer, params):
    d = df[df.scorer == scorer]
    if params is not None:
        d = d[d.params == params]
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sim-dir", required=True)
    ap.add_argument("--out", required=True, help="output prefix")
    a = ap.parse_args()
    rows, truth = [], []
    for f in sorted(glob.glob(os.path.join(a.sim_dir, "*_mixed_summary.csv"))):
        tag = os.path.basename(f)[:-len("_mixed_summary.csv")]
        for data in ("mixed", "fwd"):
            p = os.path.join(a.sim_dir, "%s_%s_summary.csv" % (tag, data))
            if not os.path.exists(p):
                continue
            df = pd.read_csv(p)
            for name, (sc, par) in SCORERS.items():
                d = pick(df, sc, par)
                for _, r in d.iterrows():
                    rows.append(dict(tag=tag, data=data, pool=r["pool"], setting=r["setting"], scorer=name,
                                     auprc=r["auprc_mean"], auroc=r["auroc_mean"], p_at_n=r["precision_at_n_true_mean"]))
        tj = os.path.join(a.sim_dir, "%s_truth_summary.json" % tag)
        if os.path.exists(tj):
            t = json.load(open(tj)); t["tag"] = tag; truth.append(t)
    if not rows:
        raise SystemExit("no *_mixed_summary.csv found in %s" % a.sim_dir)
    long = pd.DataFrame(rows)
    long.to_csv(a.out + "_long.csv", index=False)
    tags = sorted(long.tag.unique())
    out = ["# Simulated-read reverse-complement test (PBSIM3, exact truth)\n",
           "%d simulated data sets (genome x simulation seed): %s.\n" % (len(tags), ", ".join(tags))]
    if truth:
        t = pd.DataFrame(truth)
        out.append("Reads per set %.0f-%.0f (mean %.0f); true pairs (theta >= 0.2) %.0f-%.0f; share of true pairs on opposite strands "
                   "%.1f%% (mean; the single-strand control copy has 0%%).\n" % (
                       t.n_reads.min(), t.n_reads.max(), t.n_reads.mean(), t.n_true_pairs.min(), t.n_true_pairs.max(),
                       100 * t.frac_true_pairs_opposite_strand.mean()))
    out.append("Mean AUPRC over the data sets. 'mixed' = reads as sequenced (both strands); 'fwd' = the same reads turned to the "
               "reference strand.\n")
    for pool in ("pipeline_a5", "all_pairs"):
        L = long[long.pool == pool]
        if L.empty:
            continue
        out.append("\n## Pool %s\n" % pool)
        out.append("| data | setting | maxy | expdecay (0.1, top 100) | mean top 100 |\n|---|---|---|---|---|")
        for data in ("mixed", "fwd"):
            for st in SETTINGS:
                v = []
                for name in SCORERS:
                    x = L[(L.data == data) & (L.setting == st) & (L.scorer == name)].auprc
                    v.append("%.3f" % x.mean() if len(x) else "-")
                out.append("| %s | %s | %s |" % (data, st, " | ".join(v)))
        out.append("\nEffect of the rc setting inside each data type, paired over data sets (AUPRC difference; n positive / n):\n")
        out.append("| data | scorer | rc_strand_aware - no_rc | rc_fwd_rows_only - no_rc |\n|---|---|---|---|")
        for data in ("mixed", "fwd"):
            for name in SCORERS:
                cells = []
                for st in ("rc_strand_aware", "rc_fwd_rows_only"):
                    base = L[(L.data == data) & (L.setting == "no_rc") & (L.scorer == name)].set_index("tag").auprc
                    cur = L[(L.data == data) & (L.setting == st) & (L.scorer == name)].set_index("tag").auprc
                    diff = (cur - base).dropna()
                    cells.append("%+.3f (%d/%d)" % (diff.mean(), int((diff > 0).sum()), len(diff)) if len(diff) else "-")
                out.append("| %s | %s | %s | %s |" % (data, name, cells[0], cells[1]))
    out.append("\nNote: with rc_strand_aware the 'mixed' and 'fwd' numbers should be identical (the score does not depend on which "
               "strand a read was written in); a difference would mean a bug.\n")
    with open(a.out + ".md", "w") as fh:
        fh.write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
