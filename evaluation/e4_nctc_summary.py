#!/usr/bin/env python3
"""E4 on NCTC sets: summarise tolerant_match.py results (<set>_summary.csv from Aqua, batch 31) into e4_nctc_summary.md.

Gain = AUPRC(tolerant variant) minus AUPRC(exact) on the same sketches, per data set; the table gives the mean over the sets found,
with min and max.   python3 evaluation/e4_nctc_summary.py --dir evaluation/results/batch31/e4_nctc
"""
import argparse
import glob
import os

import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dir", required=True)
    a = ap.parse_args()
    fs = sorted(glob.glob(os.path.join(a.dir, "NCTC*_summary.csv")))
    d = pd.concat([pd.read_csv(f).assign(set=os.path.basename(f).split("_")[0]) for f in fs], ignore_index=True)
    ex = d[d.y_variant == "exact"][["set", "pool", "scorer", "auprc"]].rename(columns={"auprc": "exact"})
    t = d[d.y_variant != "exact"].merge(ex, on=["set", "pool", "scorer"])
    t["gain"] = t.auprc - t.exact
    g = t.groupby(["y_variant", "scorer", "pool"]).agg(exact=("exact", "mean"), tol=("auprc", "mean"), gain=("gain", "mean"),
                                                        lo=("gain", "min"), hi=("gain", "max"), n=("set", "nunique")).reset_index()
    sets = sorted(d.set.unique(), key=lambda s: int(s[4:]))
    L = ["# E4 on NCTC sets: edit-tolerant match length (Aqua, batch 31)", "",
         "Gain = AUPRC(tolerant) minus AUPRC(exact), same sketches; mean over the %d NCTC data sets finished: %s." % (len(sets), ", ".join(sets)),
         "Written by `evaluation/e4_nctc_summary.py`.", "",
         "| scorer | pool | variant | exact AUPRC | tolerant AUPRC | mean gain | min | max | sets |", "|---|---|---|---|---|---|---|---|---|"]
    for _, r in g.sort_values(["y_variant", "scorer", "pool"]).iterrows():
        L.append("| %s | %s | %s | %.3f | %.3f | %+.4f | %+.4f | %+.4f | %d |" % (r.scorer, r.pool, r.y_variant, r.exact, r.tol, r.gain, r.lo, r.hi, r.n))
    open(os.path.join(a.dir, "e4_nctc_summary.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
