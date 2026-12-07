#!/usr/bin/env python3
"""Compare read-set groups (simulated genomes, real HiFi or Nanopore sets) from their per-seed result files.

Reads the per-seed result files TAG_mixed.csv / TAG_fwd.csv (scorer_ablation.py output, one row per mask seed, pool, rc setting,
scorer) from one or more folders. For each group: mean, min and max AUPRC over sets and mask seeds of maxy, expdecay
(decay 0.1, top 100) and meantop (top 100), per pool and rc setting, and the share of true pairs that reach each pool
(recall_scored).

Usage: python3 evaluation/compare_sim_genomes.py --group bacteria DIR --group pfalciparum DIR2 [--include PREFIX ...] --out OUT.md
A group's sets are all TAG files in its folder whose name starts with an entry of --include (default: all).
"""
import argparse
import glob
import os

import pandas as pd

KEEP = [("maxy", None), ("expdecay", "decay=0.1,top_k=100"), ("meantop", "top_k=100")]


def load(folder, include):
    rows = []
    for kind in ("mixed", "fwd"):
        for f in sorted(glob.glob(os.path.join(folder, "*_%s.csv" % kind))):
            tag = os.path.basename(f)[:-len("_%s.csv" % kind)]
            if include and not any(tag.startswith(p) for p in include):
                continue
            d = pd.read_csv(f)
            d["data"], d["tag"] = kind, tag
            rows.append(d)
    d = pd.concat(rows, ignore_index=True)
    keep = False
    for sc, par in KEEP:
        keep = keep | ((d.scorer == sc) & (d.params.isna() if par is None else (d.params == par)))
    return d[keep]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--group", nargs=2, action="append", metavar=("NAME", "DIR"), required=True)
    ap.add_argument("--include", nargs="*", default=None, help="tag prefixes to keep (applies to every group)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    parts = []
    for name, folder in a.group:
        d = load(folder, a.include)
        d["group"] = name
        parts.append(d)
    d = pd.concat(parts, ignore_index=True)
    alphas = sorted({float(p[len("pipeline_a"):]) for p in d.pool.unique() if p.startswith("pipeline_a")})
    pools = ["pipeline_a%g" % x for x in alphas] + ["all_pairs"]   # every alpha pool present, then all pairs
    L = ["# Read-set groups compared", ""]
    for name, _ in a.group:
        g = d[d.group == name]
        L.append("- %s: %d sets (%s), %d mask seeds per set" % (name, g.tag.nunique(), ", ".join(sorted(g.tag.unique())), g.seed.nunique()))
    L += ["", "## AUPRC, reads as sequenced (mixed strands), strand-aware rc (mean; min-max over sets and mask seeds)", "",
          "| Group | Pool | maxy | expdecay (0.1, top 100) | mean top 100 |", "|---|---|---|---|---|"]
    m = d[(d.data == "mixed") & (d.setting == "rc_strand_aware")]
    for name, _ in a.group:
        for pool in pools:
            cells = []
            if not ((m.group == name) & (m.pool == pool)).any():
                continue
            for sc, _p in KEEP:
                x = m[(m.group == name) & (m.pool == pool) & (m.scorer == sc)].auprc
                cells.append("%.3f (%.3f-%.3f)" % (x.mean(), x.min(), x.max()))
            L.append("| %s | %s | %s |" % (name, pool, " | ".join(cells)))
    L += ["", "## Share of true pairs that reach the pool (recall_scored; maxy rows)", "",
          "| Group | Pool | Data | no_rc | rc_fwd_rows_only | rc_strand_aware |", "|---|---|---|---|---|---|"]
    r = d[d.scorer == "maxy"].groupby(["group", "pool", "data", "setting"]).recall_scored.mean().unstack("setting")
    for name, _ in a.group:
        for pool in pools:
            for data in ("mixed", "fwd"):
                if (name, pool, data) not in r.index:
                    continue
                row = r.loc[(name, pool, data)]
                L.append("| %s | %s | %s | %.3f | %.3f | %.3f |" % (name, pool, data, row["no_rc"], row["rc_fwd_rows_only"], row["rc_strand_aware"]))
    open(a.out, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
