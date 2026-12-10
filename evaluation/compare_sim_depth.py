#!/usr/bin/env python3
"""Batch 43: read depth against genome in the simulated reverse-complement test.

P. falciparum 3D7 could only be simulated at depth 1, the four bacteria at depth 3, so genome and depth were confounded
(RESOLVE_LOG, batch 26). This runs the four bacteria at depth 1 as well and puts the three groups side by side:
bacteria depth 3 (--depth3), bacteria depth 1 (--depth1), P. falciparum depth 1 (from --depth3's folder, which also holds it).

  python3 evaluation/compare_sim_depth.py --depth3 evaluation/results/sim_rc/per_set \
      --pf evaluation/results/sim_rc_pfalciparum/per_set --depth1 evaluation/results/sim_rc_depth1/per_set \
      --out evaluation/results/batch43/summary

Reads as sequenced (mixed strands), strand-aware scoring; mean AUPRC over the 3 simulation seeds per genome, theta >= 0.2;
pools: all pairs and the candidate pools alpha 5, 10, 20 (with the share of true pairs each pool holds).
Writes <out>.md and <out>_long.csv.
"""
import argparse
import glob
import json
import os

import pandas as pd

SCORES = [("maxy", "", "max y (original)"), ("expdecay", "decay=0.1,top_k=100", "exp-decay 0.1, top 100 (default)"),
          ("meantop", "top_k=100", "mean of top 100"), ("expdecay", "decay=0.02,top_k=all", "exp-decay 0.02, all masks")]
POOLS = ["all_pairs", "pipeline_a5", "pipeline_a10", "pipeline_a20"]


def load(folder, group, keep):
    rows = []
    for f in sorted(glob.glob(os.path.join(folder, "*_mixed_summary.csv"))):
        tag = os.path.basename(f)[: -len("_mixed_summary.csv")]
        genome = tag.rsplit("_s", 1)[0]
        if not keep(genome):
            continue
        t = json.load(open(os.path.join(folder, tag + "_truth_summary.json")))
        s = pd.read_csv(f)
        s = s[s.setting == "rc_strand_aware"].copy()
        s["params"] = s["params"].fillna("")
        s["group"], s["genome"], s["tag"] = group, genome, group + ":" + tag
        s["n_reads"], s["true_per_read"] = t["n_reads"], t["n_true_pairs"] / t["n_reads"]
        s["opp"] = t["frac_true_pairs_opposite_strand"]
        rows.append(s)
    return pd.concat(rows, ignore_index=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--depth3", required=True)
    ap.add_argument("--depth1", required=True)
    ap.add_argument("--pf", default=None, help="folder with the P. falciparum depth-1 sets (default: --depth3)")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    pf = lambda g: g.startswith("pfalciparum")
    d = pd.concat([load(a.depth3, "bacteria, depth 3", lambda g: not pf(g)),
                   load(a.depth1, "bacteria, depth 1", lambda g: not pf(g)),
                   load(a.pf or a.depth3, "P. falciparum, depth 1", pf)], ignore_index=True)
    lab = {(s, p): l for s, p, l in SCORES}
    d["score"] = [lab.get((s, p)) for s, p in zip(d.scorer, d.params)]
    d = d.dropna(subset=["score"])
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    d.to_csv(a.out + "_long.csv", index=False)
    groups = ["bacteria, depth 3", "bacteria, depth 1", "P. falciparum, depth 1"]
    # per genome first, then over genomes, so each genome weighs the same
    per_g = d.groupby(["group", "genome", "pool", "score"]).agg(auprc=("auprc_mean", "mean"), recall=("recall_scored_mean", "mean")).reset_index()
    g = per_g.groupby(["group", "pool", "score"]).agg(auprc=("auprc", "mean"), recall=("recall", "mean"),
                                                      lo=("auprc", "min"), hi=("auprc", "max")).reset_index()
    info = d.drop_duplicates("tag").groupby("group").agg(sets=("tag", "nunique"), genomes=("genome", "nunique"), reads=("n_reads", "mean"),
                                                         tpr=("true_per_read", "mean"), opp=("opp", "mean"))
    L = ["# Simulated reads: depth against genome (batch 43)", "",
         "Reads as sequenced, strand-aware scoring, 500 masks, mask seeds 1-3; mean over genomes of the mean over 3 simulation seeds; "
         "AUPRC with theta >= 0.2. Range: lowest and highest genome. Written by `evaluation/compare_sim_depth.py`.", "",
         "| Group | Sets | Genomes | Reads per set | True pairs per read | Opposite-strand share |", "|---|---|---|---|---|---|"]
    for gr in groups:
        r = info.loc[gr]
        L.append("| %s | %d | %d | %.0f | %.2f | %.1f%% |" % (gr, r.sets, r.genomes, r.reads, r.tpr, 100 * r.opp))
    for pool in POOLS:
        L += ["", "## %s" % pool.replace("pipeline_a", "candidate pool, alpha ").replace("all_pairs", "all pairs"), "",
              "| Score | " + " | ".join(groups) + " |", "|---|" + "---|" * len(groups)]
        for _, _, l in SCORES:
            cells = []
            for gr in groups:
                r = g[(g.group == gr) & (g.pool == pool) & (g.score == l)]
                cells.append("-" if r.empty else ("%.3f (%.3f-%.3f)" % (r.auprc.iloc[0], r.lo.iloc[0], r.hi.iloc[0])
                                                    if r.lo.iloc[0] != r.hi.iloc[0] else "%.3f" % r.auprc.iloc[0]))
            L.append("| %s | " % l + " | ".join(cells) + " |")
        if pool != "all_pairs":
            r = g[(g.pool == pool) & (g.score == SCORES[0][2])].set_index("group").recall
            L.append("")
            L.append("Share of true pairs in the pool: " + "; ".join("%s %.1f%%" % (gr, 100 * r[gr]) for gr in groups if gr in r))
    L += ["", "## Per genome (all pairs)", "", "| Genome | Depth | " + " | ".join(l for _, _, l in SCORES) + " |",
          "|---|---|" + "---|" * len(SCORES)]
    for (gr, gen), x in per_g[per_g.pool == "all_pairs"].groupby(["group", "genome"]):
        v = x.set_index("score").auprc
        L.append("| %s | %s | " % (gen, gr.split(", ")[1]) + " | ".join("%.3f" % v[l] for _, _, l in SCORES) + " |")
    open(a.out + ".md", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
