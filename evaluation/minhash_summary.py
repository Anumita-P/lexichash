#!/usr/bin/env python3
"""MinHash against LexicHash over the NCTC data sets.

Reads the per-data-set files of evaluation/minhash_baseline.py (<dir>/<data set>.csv) and the long table of the LexicHash scorer
comparison (evaluation/results/nctc41_aqua/multi_dataset_long.csv, written by multi_dataset_eval.py) and writes

  <out>.md   mean AUPRC / AUROC / precision at n_true over the data sets for MinHash at every k (pools `top_5n` = the 5n best pairs,
             the size of the LexicHash `pipeline_a5` pool, and `all_returned`) next to LexicHash max-y, exp-decay (0.1, top 100) and
             mean of the top 100 in the pool `pipeline_a5`; paired differences with a bootstrap 95 % interval over data sets and the
             number of data sets won; the best k per data set (an oracle: optimistic, it uses the ground truth to pick k) and how
             far each single k is from it
  <out>.csv  one row per data set, method and pool (mean over seeds)

  python3 evaluation/minhash_summary.py --minhash-dir results/minhash_nctc \
      --long-csv evaluation/results/nctc41_aqua/multi_dataset_long.csv --out evaluation/results/minhash_nctc41/minhash_vs_lexichash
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

LEX = [("maxy", "LexicHash max-y (original)"), ("expdecay(0.1,100)", "LexicHash exp-decay (0.1, top 100)"),
       ("meantop100", "LexicHash mean of top 100")]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--minhash-dir", required=True)
    ap.add_argument("--long-csv", required=True)
    ap.add_argument("--lex-pool", default="pipeline_a5")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    files = sorted(glob.glob(os.path.join(a.minhash_dir, "*.csv")))
    mh = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    m = (mh.groupby(["dataset", "k", "pool"])[["auroc", "auprc", "precision_at_n_true", "n_scored", "recall_scored"]]
         .mean().reset_index())
    lex = pd.read_csv(a.long_csv)
    ds = sorted(set(m.dataset) & set(lex.dataset))
    m, lex = m[m.dataset.isin(ds)], lex[lex.dataset.isin(ds)]
    L = lex[lex.pool == a.lex_pool].pivot_table(index="dataset", columns="scorer", values=["auprc", "auroc", "precision_at_n_true"])

    rows = []
    for (k, pool), g in m.groupby(["k", "pool"]):
        for d, r in g.set_index("dataset").iterrows():
            rows.append(dict(dataset=d, method="MinHash k=%d" % k, pool=pool, auroc=r.auroc, auprc=r.auprc,
                             precision_at_n_true=r.precision_at_n_true, n_scored=r.n_scored))
    for sc, _ in LEX:
        for d in ds:
            rows.append(dict(dataset=d, method="LexicHash " + sc, pool=a.lex_pool, auroc=L.loc[d, ("auroc", sc)],
                             auprc=L.loc[d, ("auprc", sc)], precision_at_n_true=L.loc[d, ("precision_at_n_true", sc)], n_scored=""))
    pd.DataFrame(rows).to_csv(a.out + ".csv", index=False)

    ks = sorted(m.k.unique())
    out = ["# MinHash against LexicHash on %d NCTC data sets" % len(ds), "",
           "No reverse complements; theta >= 0.2; mean over seeds per data set, then over data sets. MinHash: original pairing and "
           "scoring code with vectorised sketching (evaluation/minhash_baseline.py), %s hash functions, k as listed. Pool `top_5n` has the "
           "size of the LexicHash `%s` pool (5n pairs); `all_returned` is everything MinHash returns (more pairs for small k)." % (
               int(mh.n_hash.iloc[0]), a.lex_pool), ""]
    out += ["## Mean over data sets", "", "| method | pool | AUPRC | AUROC | precision at n_true | pairs scored |", "|---|---|---|---|---|---|"]
    for sc, lab in LEX:
        out.append("| %s | %s | %.3f | %.3f | %.3f | |" % (lab, a.lex_pool, L[("auprc", sc)].mean(), L[("auroc", sc)].mean(),
                                                         L[("precision_at_n_true", sc)].mean()))
    for k in ks:
        for pool in ("top_5n", "all_returned"):
            g = m[(m.k == k) & (m.pool == pool)]
            out.append("| MinHash k=%d | %s | %.3f | %.3f | %.3f | %.0f |" % (k, pool, g.auprc.mean(), g.auroc.mean(),
                                                                            g.precision_at_n_true.mean(), g.n_scored.mean()))
    out += ["", "## Paired difference in AUPRC, LexicHash minus MinHash (pool top_5n), over data sets", "",
            "| LexicHash scorer | MinHash k | mean difference | 95 % interval | LexicHash better on |", "|---|---|---|---|---|"]
    for sc, lab in LEX:
        for k in ks:
            g = m[(m.k == k) & (m.pool == "top_5n")].set_index("dataset").auprc.reindex(ds)
            diff = (L[("auprc", sc)].reindex(ds) - g).dropna()
            lo, hi = boot_ci(diff.values)
            out.append("| %s | %d | %+.3f | %+.3f to %+.3f | %d of %d |" % (lab, k, diff.mean(), lo, hi, int((diff > 0).sum()), len(diff)))
    piv = m[m.pool == "top_5n"].pivot_table(index="dataset", columns="k", values="auprc").reindex(ds)
    best = piv.max(axis=1)
    out += ["", "## Which k is best?", "", "Best k per data set (pool top_5n, by AUPRC): " +
            ", ".join("k=%d: %d data sets" % (k, int((piv.idxmax(axis=1) == k).sum())) for k in ks) + ".", "",
            "Mean AUPRC with the best k chosen per data set using the ground truth (an optimistic oracle): %.3f. "
            "Mean AUPRC loss of a single fixed k against that oracle:" % best.mean(), "",
            "| fixed k | mean AUPRC | loss against the per-data-set oracle | worst data set (AUPRC) |", "|---|---|---|---|"]
    for k in ks:
        out.append("| %d | %.3f | %.3f | %.3f (%s) |" % (k, piv[k].mean(), (best - piv[k]).mean(), piv[k].min(), piv[k].idxmin()))
    with open(a.out + ".md", "w") as fh:
        fh.write("\n".join(out) + "\n")
    print("\n".join(out))


if __name__ == "__main__":
    main()
