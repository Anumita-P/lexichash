#!/usr/bin/env python3
"""U1 summary: method rankings at truth thresholds 0.1, 0.2 and 0.3 (reads threshold_rescore.py output, one CSV per data set).

  python3 evaluation/threshold_summary.py --in-dir results/threshold --out evaluation/results/threshold/summary.md

Writes mean AUPRC per method, sketch size and threshold; the ranking of methods within each sketch size; and the paired differences
behind the paper's claims, with 95 % bootstrap intervals (10,000 resamples of data sets, seed 0) and the number of sets where the first
is better.
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd

LAB = {"ours_maxy": "ours, max y", "ours_expdecay_0.1_top100": "ours, exp-decay (0.1, top 100)", "ours_mean_top100": "ours, mean of top 100",
       "ours_expdecay_0.02_all": "ours, exp-decay (0.02, all masks)", "ours_count_ge14": "ours, count of y >= 14",
       "authors_lexichash": "authors' LexicHash (max y)", "mash_k12": "Mash k=12", "minimap2_ava_pb": "minimap2 ava-pb"}
PAIRS = [(("ours_expdecay_0.1_top100", 100), ("mash_k12", 100)),
         (("ours_expdecay_0.1_top100", 100), ("authors_lexichash", 100)),
         (("ours_expdecay_0.02_all", 500), ("mash_k12", 500)),
         (("ours_expdecay_0.1_top100", 500), ("mash_k12", 500)),
         (("mash_k12", 1000), ("ours_expdecay_0.02_all", 500)),
         (("minimap2_ava_pb", 0), ("ours_expdecay_0.02_all", 500)),
         (("ours_maxy", 500), ("authors_lexichash", 500))]


def boot(d, n=10000, seed=0):
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(d), size=(n, len(d)))
    m = d[idx].mean(axis=1)
    return np.percentile(m, 2.5), np.percentile(m, 97.5)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--in-dir", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    d = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(a.in_dir, "NCTC*.csv")))], ignore_index=True)
    ns = d.set.nunique()
    m = d.pivot_table(index=["method", "sketch"], columns="theta", values="auprc", aggfunc="mean")
    pos = d.groupby("theta").n_pos.sum() / ns
    L = ["# U1: rankings at truth thresholds 0.1, 0.2 and 0.3 (%d NCTC data sets, all pairs)" % ns, "",
         "Written by `evaluation/threshold_summary.py` from `evaluation/threshold_rescore.py` output. One mask seed (1) and one run per",
         "method, so the 0.2 column differs slightly from the baseline table (3 seeds for ours). True pairs per set, mean: " +
         ", ".join("%.0f at %.1f" % (v, t) for t, v in pos.items()) + ".", "", "## Mean AUPRC", "",
         "| method | sketch | 0.1 | 0.2 | 0.3 |", "|---|---|---|---|---|"]
    for (meth, sk), r in m.sort_index().iterrows():
        L.append("| %s | %s | %.3f | %.3f | %.3f |" % (LAB[meth], sk if sk else "-", r[0.1], r[0.2], r[0.3]))
    L += ["", "## Ranking within each sketch size (best first)", ""]
    for sk in (100, 500):
        for t in (0.1, 0.2, 0.3):
            col = m[t][[i for i in m.index if i[1] == sk]].sort_values(ascending=False)
            L.append("- %d per read, theta %.1f: %s" % (sk, t, " > ".join("%s %.3f" % (LAB[i[0]], v) for i, v in col.items())))
    L += ["", "## Paired differences (first minus second)", "", "| first | second | theta | mean | 95 % interval | first better on |",
          "|---|---|---|---|---|---|"]
    w = d.pivot_table(index="set", columns=["method", "sketch", "theta"], values="auprc")
    for (f1, s1), (f2, s2) in PAIRS:
        for t in (0.1, 0.2, 0.3):
            diff = (w[(f1, s1, t)] - w[(f2, s2, t)]).values
            lo, hi = boot(diff)
            L.append("| %s (%s) | %s (%s) | %.1f | %+.3f | %+.3f to %+.3f | %d of %d |" % (
                LAB[f1], s1 or "-", LAB[f2], s2 or "-", t, diff.mean(), lo, hi, int((diff > 0).sum()), len(diff)))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    open(a.out, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
