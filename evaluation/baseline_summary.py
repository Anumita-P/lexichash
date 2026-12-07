#!/usr/bin/env python3
"""One table for the 41 NCTC data sets: our LexicHash (C++, new scorers), the authors' original LexicHash and MinHash (their own
Python code, unmodified), Mash 2.3 and minimap2 2.31 (official releases). Same reads, DALIGNER truth (same-strand only),
theta >= 0.2, all C(n, 2) pairs with unscored pairs = 0; no reverse complements anywhere (minimap2: same-strand PAF lines only,
Mash: -n). Mean over data sets; for LexicHash (ours) first the mean over its 3 mask seeds per data set.

Scorers of our LexicHash are the five fixed beforehand (not the best of the grid): max-y (the original score, C++), exp-decay
(0.1, top 100), mean of top 100, exp-decay (0.02, all masks), count of y >= 14. With 100 masks "top 100" is all masks.

  python3 evaluation/baseline_summary.py --minimap2 DIR --mash DIR --original DIR --ours100 DIR --ours500 DIR --out PREFIX
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd

OURS = [("maxy", None, "max-y (original score, C++)"), ("expdecay", "decay=0.1,top_k=100", "exp-decay (0.1, top 100)"),
        ("meantop", "top_k=100", "mean of top 100"), ("expdecay", "decay=0.02,top_k=all", "exp-decay (0.02, all masks)"),
        ("count_ge", "t=14", "count of y >= 14")]


def load(d, pattern="*.csv"):
    fs = [f for f in sorted(glob.glob(os.path.join(d, pattern))) if not f.endswith("_summary.csv") or pattern.endswith("_summary.csv")]
    return pd.concat([pd.read_csv(f) for f in fs], ignore_index=True)


def ours(d, masks):
    rows = []
    for f in sorted(glob.glob(os.path.join(d, "*_summary.csv"))):
        name = os.path.basename(f)[:-len("_summary.csv")]
        s = pd.read_csv(f)
        s = s[s.setting == "no_rc"]
        for sc, par, label in OURS:
            h = s[(s.scorer == sc) & ((s.params == par) if par else s.params.isna())]
            for pool, g in h.groupby("pool"):
                rows.append(dict(dataset=name, method="LexicHash, ours: " + label, sketch=masks, pool=pool,
                                 auprc=g.auprc_mean.iloc[0], auroc=g.auroc_mean.iloc[0], precision_at_n_true=g.precision_at_n_true_mean.iloc[0]))
    return pd.DataFrame(rows)


def boot(d, n=5000):
    d = np.asarray(d, dtype=float)
    rng = np.random.default_rng(0)
    m = rng.choice(d, (n, len(d))).mean(axis=1)
    return d.mean(), np.percentile(m, 2.5), np.percentile(m, 97.5), int((d > 0).sum()), len(d)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ("minimap2", "mash", "original", "ours100", "ours500", "out"):
        ap.add_argument("--" + k, required=k != "original")
    ap.add_argument("--cpp-time", default=None, help="folder of evaluation/time_lexichash_cpp.py results")
    ap.add_argument("--original-minhash", default=None, help="folder of run_original.py results with MinHash rows (from Aqua)")
    a = ap.parse_args()
    parts = []
    mm = load(a.minimap2)
    mm = mm[mm.method.str.startswith("minimap2") & (mm.strands == "fwd")]
    for (meth, score), g in mm.groupby(["method", "score"]):
        if score == "chain_s1":
            continue
        g = g.assign(method="%s (score: %s)" % (meth, {"matches": "matching bases", "theta_est": "overlap fraction"}[score]), sketch="")
        parts.append(g[["dataset", "method", "sketch", "pool", "auprc", "auroc", "precision_at_n_true"]])
    ms = load(a.mash)
    for (k, s), g in ms.groupby(["k", "sketch_size"]):
        g = g.assign(method="Mash 2.3, k=%d" % k, sketch=s)
        parts.append(g[["dataset", "method", "sketch", "pool", "auprc", "auroc", "precision_at_n_true"]])
    for d in [x for x in (a.original, a.original_minhash) if x]:
        og = load(d)
        og = og.groupby(["dataset", "method", "n_hash", "k", "pool"], dropna=False)[["auprc", "auroc", "precision_at_n_true"]].mean().reset_index()
        for (meth, h, k), g in og.groupby(["method", "n_hash", "k"], dropna=False):
            lab = "LexicHash, original (authors' Python): max-y" if meth == "original lexichash" else "MinHash, original (authors' Python), k=%d" % int(k)
            g = g.assign(method=lab, sketch=int(h))
            parts.append(g[["dataset", "method", "sketch", "pool", "auprc", "auroc", "precision_at_n_true"]])
    parts += [ours(a.ours100, 100), ours(a.ours500, 500)]
    long = pd.concat(parts, ignore_index=True)
    long["pool"] = long.pool.replace({"pipeline_a5": "top_5n"})
    long = long[long.dataset.isin(set(mm.dataset))]
    nd = long.dataset.nunique()
    lines = ["# Baselines on the 41 NCTC data sets", "",
             "Same reads and DALIGNER truth (same-strand overlaps only), theta >= 0.2, all C(n, 2) pairs (unscored = 0), no reverse "
             "complements anywhere. Pools: `all_pairs`, and `top_5n` = the 5n best-scored pairs (for LexicHash the `pipeline_a5` "
             "candidate pool). Sketch = masks / hash functions per read. Data sets: %d. Produced by evaluation/baseline_summary.py." % nd, ""]
    for pool in ("all_pairs", "top_5n"):
        lines += ["## Mean over data sets, pool %s" % pool, "", "| method | sketch | AUPRC | AUROC | precision at n_true | data sets |",
                  "|---|---|---|---|---|---|"]
        t = long[long.pool == pool].groupby(["method", "sketch"], dropna=False).agg(
            auprc=("auprc", "mean"), auroc=("auroc", "mean"), p=("precision_at_n_true", "mean"), n=("dataset", "nunique")).reset_index()
        t["sk"] = pd.to_numeric(t.sketch, errors="coerce").fillna(0)
        for _, r in t.sort_values(["sk", "auprc"], ascending=[True, False]).iterrows():
            lines.append("| %s | %s | %.3f | %.3f | %.3f | %d |" % (r.method, r.sketch, r.auprc, r.auroc, r.p, r.n))
        lines.append("")
    # oracle best k for original MinHash (the paper chose k per data set)
    omh = long[long.method.str.startswith("MinHash, original")]
    if len(omh):
        lines += ["## Original MinHash with the best k per data set (chosen with the truth, as in the LexicHash paper; optimistic)", "",
                  "| sketch | pool | AUPRC |", "|---|---|---|"]
        for (sk, pool), g in omh.groupby(["sketch", "pool"]):
            lines.append("| %s | %s | %.3f |" % (sk, pool, g.groupby("dataset").auprc.max().mean()))
        lines.append("")
    # paired differences, all pairs
    piv = long[long.pool == "all_pairs"].pivot_table(index="dataset", columns=["method", "sketch"], values="auprc")
    def col(m, s):
        for c in piv.columns:
            if c[0] == m and str(c[1]) == str(s):
                return piv[c]
        return None
    comps = []
    for _, _, lab in OURS:
        m = "LexicHash, ours: " + lab
        for sk in (100, 500):
            comps.append((m, sk, "LexicHash, original (authors' Python): max-y", sk))
            comps.append((m, sk, "Mash 2.3, k=12", sk))
            for k in range(7, 17):
                comps.append((m, sk, "MinHash, original (authors' Python), k=%d" % k, sk))
        comps.append((m, 500, "minimap2 ava-pb (score: overlap fraction)", ""))
    comps.append(("Mash 2.3, k=12", 1000, "minimap2 ava-pb (score: overlap fraction)", ""))
    lines += ["## Paired AUPRC difference (first minus second), all pairs, over data sets", "",
              "| first | second | mean | 95 % bootstrap interval | first better on |", "|---|---|---|---|---|"]
    for m1, s1, m2, s2 in comps:
        c1, c2 = col(m1, s1), col(m2, s2)
        if c1 is None or c2 is None:
            continue
        d = (c1 - c2).dropna()
        mu, lo, hi, w, n = boot(d.values)
        lines.append("| %s (%s) | %s (%s) | %+.3f | %+.3f to %+.3f | %d of %d |" % (m1, s1, m2, s2 if s2 != "" else "-", mu, lo, hi, w, n))
    # run time and memory (one thread, one machine; medians over the data sets that have a timing)
    tm = []
    raw = load(a.minimap2)
    for meth, g in raw.drop_duplicates(["dataset", "method"]).groupby("method"):
        if meth.startswith("minimap2"):      # the LexicHash rows there were timed with reverse complements; see --cpp-time
            tm.append((meth, "", g))
    if a.cpp_time:
        ct = load(a.cpp_time)
        for (meth, h), g in ct.groupby(["method", "n_hash"]):
            tm.append((meth.replace("(ref)", "(ours, reference sketching)").replace("(fast)", "(ours, fast sketching, branch sketch-speed)"), int(h), g))
    msr = load(a.mash)
    for (k, sk), g in msr.drop_duplicates(["dataset", "k", "sketch_size"]).groupby(["k", "sketch_size"]):
        if k == 12:
            tm.append(("Mash 2.3, k=12 (sketch + dist)", sk, g))
    for d in [x for x in (a.original, a.original_minhash) if x]:
        og = load(d)
        og = og[og.threads == 1] if "threads" in og else og
        for (meth, h, k), g in og.drop_duplicates(["dataset", "method", "n_hash", "k", "repeat"]).groupby(["method", "n_hash", "k"], dropna=False):
            if meth == "original minhash" and int(k) != 12:
                continue
            tm.append(("%s (authors' Python)%s" % (meth.replace("original ", "").replace("lexichash", "LexicHash").replace("minhash", "MinHash"),
                                                   "" if meth == "original lexichash" else ", k=%d" % int(k)), int(h), g))
    lines += ["", "## Run time and peak memory, one thread (median over the data sets timed)", "",
              "Measured with os.wait4 on the process of each tool, on the same machine (the 2-core x86-64 sandbox) one run at a time "
              "(two data sets side by side on the 2 cores for the original code, Mash and LexicHash C++). LexicHash C++ = sketching + pair "
              "stage at alpha 5 (pool of 5n pairs), no reverse complements, the same settings as the original-code runs. The authors note that their MinHash is a Python implementation "
              "that could be optimised, so its times are not directly comparable.", "",
              "| method | sketch | wall s | CPU s | peak memory MB | data sets |", "|---|---|---|---|---|---|"]
    for meth, sk, g in tm:
        lines.append("| %s | %s | %.1f | %.1f | %.0f | %d |" % (meth, sk, g.wall_s.median(), g.cpu_s.median(), g.maxrss_mb.median(), g.dataset.nunique()))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    long.to_csv(a.out + "_long.csv", index=False)
    with open(a.out + ".md", "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
