#!/usr/bin/env python3
"""Batch 42: Mash and minimap2 on the 12 real E. coli read sets, beside LexicHash.

  python3 evaluation/real_baselines_summary.py --runs results/batch42/runs --lexichash results/real_reads \
      --out results/batch42/summary.md

Inputs: the per-set CSVs of evaluation/baseline_minimap2.py (`mm2_<set>_<mixed|fwd>.csv`) and evaluation/baseline_mash.py
(`mash_<set>_<mixed|fwd>.csv`) run on the sets made by evaluation/prepare_long_reads.py (3 HiFi and 3 Nanopore windows, plus 3
held-out windows of each, `_h_`), and the LexicHash per-set summaries (`<set>_mixed_summary.csv`) of hpc/job_real.sh.
Comparison as in Section 3.6: reads as sequenced (mixed strands), all pairs, theta >= 0.2. Each tool is run in its own mode
for mixed strands: minimap2 keeping both strands, Mash canonical, LexicHash strand-aware (500 masks, mask seeds 1-3 averaged).
The forward-strand copies (`fwd`; minimap2 and Mash same-strand) are reported in a second table.
"""
import argparse
import glob
import os

import pandas as pd


def kind(s):
    return ("HiFi" if "hifi" in s else "Nanopore") + (" held-out" if "_h_" in s else "")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", required=True)
    ap.add_argument("--lexichash", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rows = []
    for f in glob.glob(os.path.join(a.runs, "*_mixed.csv")) + glob.glob(os.path.join(a.runs, "*_fwd.csv")):
        d = pd.read_csv(f)
        d["version"] = "mixed" if f.endswith("_mixed.csv") else "fwd"
        d["set"] = d.dataset.str.replace(r"_(mixed|fwd)$", "", regex=True)
        rows.append(d)
    b = pd.concat(rows, ignore_index=True)
    b = b[b.pool == "all_pairs"].copy()
    mash = b.method.str.startswith("Mash")
    b["config"] = b.method + " (" + b.score.astype(str) + ")"
    b.loc[mash, "config"] = ("Mash k=" + b.loc[mash, "k"].astype(int).astype(str) + ", "
                             + b.loc[mash, "sketch_size"].astype(int).astype(str) + " hashes")
    b["mode"] = b.strands
    b["kind"] = b.set.map(kind)
    b.to_csv(os.path.join(a.runs, "..", "baselines_all_pairs_long.csv"), index=False)

    lh = []
    for f in glob.glob(os.path.join(a.lexichash, "*_mixed_summary.csv")):
        s = pd.read_csv(f)
        s = s[(s.pool == "all_pairs") & (s.setting == "rc_strand_aware")].copy()
        s["params"] = s["params"].fillna("")
        s["set"] = os.path.basename(f)[:-len("_mixed_summary.csv")]
        lh.append(s)
    lh = pd.concat(lh, ignore_index=True)
    lh["kind"] = lh.set.map(kind)
    pick = {("maxy", ""): "LexicHash, max y (original score)", ("meantop", "top_k=100"): "LexicHash, mean of top 100",
            ("expdecay", "decay=0.1,top_k=100"): "LexicHash, exp-decay (0.1, top 100)",
            ("expdecay", "decay=0.02,top_k=all"): "LexicHash, exp-decay (0.02, all masks)"}
    lh["config"] = [pick.get((sc, pa)) for sc, pa in zip(lh.scorer, lh.params)]
    lh = lh.dropna(subset=["config"])
    lhp = lh.pivot_table(index="config", columns="kind", values="auprc_mean", aggfunc="mean")

    cols = ["HiFi", "HiFi held-out", "Nanopore", "Nanopore held-out"]
    mixed = b[(b.version == "mixed") & (((b.method.str.startswith("Mash")) & (b["mode"] == "canonical")) |
                                        ((b.method.str.startswith("minimap2")) & (b["mode"] == "both")))]
    bp = mixed.pivot_table(index="config", columns="kind", values="auprc", aggfunc="mean")
    def mkey(x):
        return (int(x.split("k=")[1].split(",")[0]), int(x.split(", ")[1].split()[0]))
    order_bl = sorted([c for c in bp.index if c.startswith("minimap2") and "theta_est" in c]) + \
        sorted([c for c in bp.index if c.startswith("Mash")], key=mkey)
    L = ["# Real reads: Mash and minimap2 beside LexicHash (batch 42)", "",
         "Mean AUPRC over the 3 sets of each kind; reads as sequenced (both strands), all pairs, theta >= 0.2. minimap2 2.31 "
         "(official binary, both strands kept), Mash 2.3 (official binary, canonical k-mers), LexicHash strand-aware at 500 masks "
         "(mask seeds 1-3 averaged per set). Written by `evaluation/real_baselines_summary.py`.", "",
         "| Method | " + " | ".join(cols) + " |", "|---|" + "---|" * len(cols)]
    for c in pick.values():
        if c in lhp.index:
            L.append("| %s | " % c + " | ".join("%.3f" % lhp.loc[c, k] if k in lhp.columns else "-" for k in cols) + " |")
    for c in order_bl:
        L.append("| %s | " % c + " | ".join("%.3f" % bp.loc[c, k] if k in bp.columns else "-" for k in cols) + " |")
    L.append("")
    # per-set wins of the all-masks decay against the best minimap2 and Mash k=12 s=500 rows
    best = lh[lh.config == pick[("expdecay", "decay=0.02,top_k=all")]].set_index("set").auprc_mean
    for ref in ["minimap2 ava-pb (theta_est)", "minimap2 ava-ont (theta_est)", "Mash k=12, 500 hashes", "Mash k=21, 1000 hashes"]:
        r = mixed[mixed.config == ref]
        if len(r) == 0:
            continue
        r = r.groupby("set").auprc.mean()
        diff = (best - r).dropna()
        L.append("- LexicHash exp-decay (0.02, all masks) minus %s: mean %+.3f over %d sets, better on %d (HiFi %+.3f, Nanopore %+.3f)."
                 % (ref, diff.mean(), len(diff), int((diff > 0).sum()), diff[diff.index.str.contains("hifi")].mean(),
                    diff[diff.index.str.contains("ont")].mean()))
    L.append("")
    fwd = b[(b.version == "fwd") & (b["mode"] == "fwd")]
    fp = fwd.pivot_table(index="config", columns="kind", values="auprc", aggfunc="mean")
    L += ["## Forward-strand copies (every read on the forward strand; same-strand modes)", "",
          "| Method | " + " | ".join(cols) + " |", "|---|" + "---|" * len(cols)]
    for c in [x for x in order_bl if x in fp.index]:
        L.append("| %s | " % c + " | ".join("%.3f" % fp.loc[c, k] if k in fp.columns else "-" for k in cols) + " |")
    L.append("")
    tm = b[(b.version == "mixed")].groupby(["config", "kind"]).wall_s.median().unstack()
    L += ["## Run time (median wall seconds per set, one thread, shared two-core sandbox; indicative only)", "",
          "| Method | " + " | ".join(cols) + " |", "|---|" + "---|" * len(cols)]
    for c in [x for x in order_bl if x in tm.index and ("theta_est" in x or "500 hashes" in x)]:
        L.append("| %s | " % c + " | ".join("%.1f" % tm.loc[c, k] if k in tm.columns else "-" for k in cols) + " |")
    open(a.out, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
