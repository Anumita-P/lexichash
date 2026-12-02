#!/usr/bin/env python3
"""Leave-one-data-set-out choice of the scorer parameters.

The decay and top-k of the new scorer were first looked at on NCTC1080. To show that the gain does not come from tuning on the data
it is scored on, this script chooses the parameters on 40 NCTC data sets and scores them on the 41st, for every data set in turn.

Input: the raw per-data-set files of the scorer comparison (<runs>/<data set>.csv from evaluation/scorer_ablation.py: all scorers
and the whole parameter grid, seeds averaged per data set). For each pool (all_pairs, pipeline_a5) and each candidate family:

  expdecay        the 40 grid points  decay in {0.01 .. 0.9} x top_k in {10, 25, 50, 100, all}
  all families    those plus mean of the top k (4), count of masks with y >= t (6) and the likelihood-style sum (1)

the candidate with the best mean AUPRC on the 40 training data sets is applied to the held-out data set. Reported (mean over the 41
held-out AUPRC values, paired differences with a 95 % bootstrap interval over data sets, data sets won):
  max-y                       the original LexicHash score
  default                     the setting of the code, decay 0.1 and top 100 (fixed in advance, no selection)
  leave-one-out choice        the procedure above
  best fixed on all 41        in-sample, optimistic
  best per data set           oracle, optimistic
and how often each candidate was chosen.

  python3 evaluation/loo_parameter_selection.py --runs evaluation/results/nctc41_aqua/runs \
      --out evaluation/results/nctc41_aqua/loo_parameter_selection
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from multi_dataset_eval import boot_ci  # noqa: E402

DEFAULT = "expdecay|decay=0.1,top_k=100"


def load(runs_dir):
    frames = []
    for f in sorted(glob.glob(os.path.join(runs_dir, "*.csv"))):
        if f.endswith("_summary.csv"):
            continue
        d = pd.read_csv(f)
        d = d[d.setting == "no_rc"].copy()
        d["dataset"] = os.path.basename(f)[:-4]
        frames.append(d)
    d = pd.concat(frames, ignore_index=True)
    d["cand"] = d.scorer + "|" + d.params.fillna("")
    return d


def select_loo(P, cands):
    """P: data sets x candidates AUPRC. Returns (chosen candidate, held-out AUPRC) per data set."""
    chosen, score = {}, {}
    for h in P.index:
        train = P.drop(index=h)[cands].mean()
        c = train.idxmax()
        chosen[h], score[h] = c, P.loc[h, c]
    return pd.Series(chosen), pd.Series(score)


def stat_line(name, x, ref):
    diff = x - ref
    lo, hi = boot_ci(diff.values)
    return "| %s | %.3f | %+.3f | %+.3f to %+.3f | %d of %d |" % (name, x.mean(), diff.mean(), lo, hi, int((diff > 0).sum()), len(diff))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    d = load(a.runs)
    names = sorted(d.dataset.unique())
    out = ["# Leave-one-data-set-out choice of the scorer parameters", "",
           "%d NCTC data sets, no reverse complements, theta >= 0.2, AUPRC averaged over seeds per data set. The parameters are chosen on "
           "40 data sets (best mean AUPRC) and applied to the 41st. Differences are against the original max-y score, paired by data "
           "set; interval = bootstrap over data sets (95 %%)." % len(names), ""]
    rows = []
    for pool in ("pipeline_a5", "all_pairs"):
        dp = d[d.pool == pool]
        P = dp.groupby(["dataset", "cand"]).auprc.mean().unstack()
        maxy = P["maxy|"]
        fam = {"expdecay only": [c for c in P.columns if c.startswith("expdecay|")],
               "all families": [c for c in P.columns if c != "maxy|"]}
        out += ["## Pool %s" % pool, "", "| score | mean AUPRC | difference to max-y | 95 % interval | data sets better than max-y |",
                "|---|---|---|---|---|", stat_line("max-y (original)", maxy, maxy).replace("+0.000 to +0.000", "-"),
                stat_line("default decay 0.1, top 100 (no selection)", P[DEFAULT], maxy)]
        sel, seen = {}, set()
        for fname, cands in fam.items():
            chosen, score = select_loo(P, cands)
            sel[fname] = chosen
            out.append(stat_line("leave-one-out choice, %s" % fname, score, maxy))
            for h in names:
                rows.append(dict(pool=pool, family=fname, heldout=h, chosen=chosen[h], auprc=score[h], maxy=maxy[h], default=P.loc[h, DEFAULT]))
            fixed = P[cands].mean().idxmax()
            if fixed not in seen:
                seen.add(fixed)
                out.append(stat_line("best fixed on all 41, in-sample (%s %s)" % tuple(fixed.split("|")), P[fixed], maxy))
        out.append(stat_line("best per data set (oracle)", P[fam["all families"]].max(axis=1), maxy))
        L = pd.DataFrame({"expdecay only": sel["expdecay only"], "all families": sel["all families"]})
        out += ["", "Candidates chosen in the 41 leave-one-out rounds (all families / expdecay only):", ""]
        for fname in ("all families", "expdecay only"):
            vc = L[fname].value_counts()
            out.append("* %s: %s" % (fname, "; ".join("%s x %d" % (c.replace("|", " "), n) for c, n in vc.items())))
        gap = (P[DEFAULT] - select_loo(P, fam["expdecay only"])[1])
        out += ["", "Default minus leave-one-out choice (expdecay only): mean %+.4f AUPRC, the default is better on %d and worse on %d "
                "data sets." % (gap.mean(), int((gap > 0).sum()), int((gap < 0).sum())), ""]
    with open(a.out + ".md", "w") as fh:
        fh.write("\n".join(out) + "\n")
    pd.DataFrame(rows).to_csv(a.out + ".csv", index=False)
    print("\n".join(out))


if __name__ == "__main__":
    main()
