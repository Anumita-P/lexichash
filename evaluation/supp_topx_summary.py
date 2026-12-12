#!/usr/bin/env python3
"""Batch 41: summary of evaluation/supp_topx.py (the authors' top-x rule against our scores, 41 NCTC sets).

  python3 evaluation/supp_topx_summary.py --runs results/supp_topx --out results/supp_topx/summary.md \
      [--check500 results/nctc41_aqua/runs --check100 results/baselines/lexichash_100masks]

Per data set the three mask seeds are averaged first. Differences are paired over data sets, with a percentile bootstrap 95 %
interval (5,000 resamples of the data sets, seed 0, as in baseline_summary.py). The authors' rule is the mean of the top 2
match lengths at 100 masks and of the top 4 at 500 (LexicHash supplement, Section B). With --check500/--check100 the per-set
values of max-y, mean of top 100 and exp-decay (0.1, top 100) are compared with the earlier runs (they must agree).
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd

LABEL = {("maxy", ""): "max-y (original score)", ("meantop", "top_k=2"): "mean of top 2", ("meantop", "top_k=3"): "mean of top 3",
         ("meantop", "top_k=4"): "mean of top 4", ("meantop", "top_k=8"): "mean of top 8",
         ("meantop", "top_k=100"): "mean of top 100 (ours)", ("expdecay", "decay=0.1,top_k=100"): "exp-decay 0.1, top 100 (ours)"}
AUTHORS = {100: ("meantop", "top_k=2"), 500: ("meantop", "top_k=4")}
OURS = [("expdecay", "decay=0.1,top_k=100"), ("meantop", "top_k=100")]


def boot(d, n=5000):
    d = np.asarray(d, dtype=float)
    rng = np.random.default_rng(0)
    m = rng.choice(d, size=(n, len(d)), replace=True).mean(axis=1)
    return d.mean(), np.percentile(m, 2.5), np.percentile(m, 97.5)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--check500", default=None)
    ap.add_argument("--check100", default=None)
    a = ap.parse_args()
    d = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(a.runs, "NCTC*.csv")))], ignore_index=True)
    d["params"] = d["params"].fillna("")
    d["key"] = list(zip(d.scorer, d.params))
    per = d.groupby(["dataset", "masks", "pool", "scorer", "params"]).auprc.mean().reset_index()
    per["key"] = list(zip(per.scorer, per.params))
    per.to_csv(os.path.join(a.runs, "per_dataset.csv"), index=False)
    n_sets = per.dataset.nunique()
    L = ["# The authors' top-x rule against our scores (batch 41)", "",
         "%d NCTC data sets, mask seeds 1-3 averaged per set, no reverse complements, theta >= 0.2. The authors' rule (LexicHash "
         "supplement, Section B) is the mean of the top 2 match lengths at 100 masks and of the top 4 at 500. Written by "
         "`evaluation/supp_topx_summary.py`." % n_sets, ""]
    for H in sorted(per.masks.unique()):
        for pool in ("pipeline_a5", "all_pairs"):
            g = per[(per.masks == H) & (per.pool == pool)]
            w = g.pivot(index="dataset", columns="key", values="auprc")
            L += ["## %d masks, %s" % (H, "alpha-5 pool" if pool == "pipeline_a5" else "all pairs"), "",
                  "| Scorer | Mean AUPRC |", "|---|---|"]
            for k, lab in LABEL.items():
                if k in w:
                    star = " **(authors' rule)**" if k == AUTHORS.get(H) else ""
                    L.append("| %s%s | %.3f |" % (lab, star, w[k].mean()))
            L += ["", "| Difference (paired over data sets) | Mean | 95 % interval | Better on |", "|---|---|---|---|"]
            base = AUTHORS[H]
            for o in OURS + [("maxy", "")]:
                diff = (w[o] - w[base]) if o != ("maxy", "") else (w[base] - w[o])
                m, lo, hi = boot(diff.values)
                lab = ("%s minus authors' rule" % LABEL[o]) if o != ("maxy", "") else "authors' rule minus max-y"
                L.append("| %s | %+.3f | %+.3f to %+.3f | %d of %d |" % (lab, m, lo, hi, int((diff > 0).sum()), len(diff)))
            L.append("")
    if a.check500 or a.check100:
        L += ["## Check against the earlier runs", ""]
        for H, dirn in ((500, a.check500), (100, a.check100)):
            if not dirn:
                continue
            worst, cnt = 0.0, 0
            for f in sorted(glob.glob(os.path.join(dirn, "NCTC*_summary.csv"))):
                name = os.path.basename(f)[:-len("_summary.csv")]
                s = pd.read_csv(f)
                s = s[s.setting == "no_rc"].copy()
                s["params"] = s["params"].fillna("")
                for sc, par in (("maxy", ""), ("meantop", "top_k=100"), ("expdecay", "decay=0.1,top_k=100")):
                    for pool in ("all_pairs", "pipeline_a5"):
                        old = s[(s.scorer == sc) & (s.params == par) & (s.pool == pool)].auprc_mean
                        new = per[(per.dataset == name) & (per.masks == H) & (per.scorer == sc) & (per.params == par) & (per.pool == pool)].auprc
                        if len(old) and len(new):
                            worst = max(worst, abs(float(old.iloc[0]) - float(new.iloc[0])))
                            cnt += 1
            L.append("- %d masks: %d values compared with `%s`; largest absolute difference %.2g." % (H, cnt, dirn, worst))
        L.append("")
    open(a.out, "w").write("\n".join(L))
    print("\n".join(L))


if __name__ == "__main__":
    main()
