#!/usr/bin/env python3
"""Mean AUPRC of selected scorers on every data type, from scorer_ablation.py summary files (mean over mask seeds per set, then
over sets). NCTC uses its no_rc runs (single-strand CLR sets); the other groups use reads as sequenced (mixed strands) with
strand-aware rc.

Usage: python3 evaluation/scorer_across_data.py --out OUT.md   (run from the repository root)
"""
import argparse
import glob

import pandas as pd

R = "evaluation/results/"
GROUPS = [("NCTC CLR", R + "nctc41_aqua/runs/*_summary.csv", "no_rc"),
          ("HiFi E. coli", R + "real_reads/hifi/*_mixed_summary.csv", "rc_strand_aware"),
          ("Nanopore E. coli", R + "real_reads/ont/*_mixed_summary.csv", "rc_strand_aware"),
          ("simulated bacteria", R + "sim_rc/per_set/*_mixed_summary.csv", "rc_strand_aware"),
          ("simulated P. falciparum", R + "sim_rc_pfalciparum/per_set/*_mixed_summary.csv", "rc_strand_aware")]
SCORERS = [("maxy", None, "max y (original)"), ("expdecay", "decay=0.1,top_k=100", "exp-decay 0.1, top 100 (default)"),
           ("meantop", "top_k=100", "mean of top 100"), ("expdecay", "decay=0.02,top_k=all", "exp-decay 0.02, all masks"),
           ("expdecay", "decay=0.01,top_k=all", "exp-decay 0.01, all masks"), ("count_ge", "t=14", "count of y >= 14"),
           ("lik", None, "likelihood")]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    L = ["# Scorers across data types (mean AUPRC)", ""]
    for pool in ("all_pairs", "pipeline_a5"):
        L += ["## Pool %s" % pool, "", "| Data (sets) | " + " | ".join(s[2] for s in SCORERS) + " |", "|---|" + "---|" * len(SCORERS)]
        for name, pat, setting in GROUPS:
            files = sorted(glob.glob(pat))
            d = pd.concat([pd.read_csv(f) for f in files])
            d = d[(d.pool == pool) & (d.setting == setting)]
            cells = []
            for sc, par, _ in SCORERS:
                x = d[(d.scorer == sc) & (d.params.isna() if par is None else (d.params == par))]
                cells.append("%.3f" % x.auprc_mean.mean())
            L.append("| %s (%d) | " % (name, len(files)) + " | ".join(cells) + " |")
        L.append("")
    open(a.out, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
