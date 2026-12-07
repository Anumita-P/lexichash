#!/usr/bin/env python3
"""Held-out check of the scorer chosen in batch 29, fixed before the held-out results exist (7 Dec 2026).

Question: on new read sets (held-out windows and reads, made with prepare_long_reads.py --offset 0.5 --exclude-reads), is
exp-decay with decay 0.02 over all masks ("candidate") better than the current default, exp-decay 0.1 over the top 100
("default"), and than mean of the top 100?
Primary comparison: candidate minus default, AUPRC, reads as sequenced (mixed strands), strand-aware rc, pool = all pairs,
per set (mean over mask seeds). Reported per read type: mean difference, sets where the candidate is better, and the range.
Secondary: the same for each alpha pool present, and candidate minus mean of top 100.
No other scorer is looked at for this decision.

Usage: python3 evaluation/heldout_check.py --dir DIR [--dir DIR2 ...] --prefix ecoli_hifi_h ecoli_ont_h --out OUT.md
DIR holds scorer_ablation.py output (NAME_mixed.csv); a set belongs to the first --prefix it starts with.
"""
import argparse
import glob
import os

import pandas as pd

CAND = ("expdecay", "decay=0.02,top_k=all")
DEFAULT = ("expdecay", "decay=0.1,top_k=100")
MEAN100 = ("meantop", "top_k=100")


def pick(d, sc):
    return d[(d.scorer == sc[0]) & (d.params == sc[1])]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dir", action="append", required=True)
    ap.add_argument("--prefix", nargs="+", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rows = []
    for folder in a.dir:
        for f in sorted(glob.glob(os.path.join(folder, "*_mixed.csv"))):
            name = os.path.basename(f)[:-len("_mixed.csv")]
            grp = next((p for p in a.prefix if name.startswith(p)), None)
            if grp is None:
                continue
            d = pd.read_csv(f)
            d = d[d.setting == "rc_strand_aware"]
            for pool in sorted(d.pool.unique()):
                x = d[d.pool == pool]
                c, df, m = (pick(x, s).auprc.mean() for s in (CAND, DEFAULT, MEAN100))
                rows.append(dict(group=grp, set=name, pool=pool, candidate=c, default=df, mean100=m))
    if not rows:
        raise SystemExit("no matching sets")
    t = pd.DataFrame(rows)
    t["cand_minus_default"] = t.candidate - t.default
    t["cand_minus_mean100"] = t.candidate - t.mean100
    t.to_csv(os.path.splitext(a.out)[0] + "_per_set.csv", index=False)
    L = ["# Held-out check: exp-decay 0.02 over all masks (candidate) against the default", "",
         "Fixed before the held-out results: primary = candidate minus default (exp-decay 0.1, top 100), AUPRC, mixed strands, "
         "strand-aware, all pairs, per set.", "",
         "| Read type | Pool | Sets | Candidate | Default | Mean top 100 | Candidate minus default (better on, range) | Candidate minus mean top 100 |",
         "|---|---|---|---|---|---|---|---|"]
    pools = ["all_pairs"] + sorted((p for p in t.pool.unique() if p != "all_pairs"), key=lambda p: float(p[len("pipeline_a"):]))
    for grp in a.prefix:
        for pool in pools:
            x = t[(t.group == grp) & (t.pool == pool)]
            if x.empty:
                continue
            dd = x.cand_minus_default
            L.append("| %s | %s | %d | %.3f | %.3f | %.3f | %+.3f (%d of %d, %+.3f to %+.3f) | %+.3f |" % (
                grp, pool, len(x), x.candidate.mean(), x.default.mean(), x.mean100.mean(), dd.mean(), (dd > 0).sum(), len(x),
                dd.min(), dd.max(), x.cand_minus_mean100.mean()))
    open(a.out, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
