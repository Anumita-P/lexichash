#!/usr/bin/env python3
"""E3: does homopolymer compression (or capping runs) help LexicHash? (batch 31; see evaluation/PLAN_batch31.md)

For every data set in a manifest the reads are reduced (raw, hpc = collapse every run to one base, cap2 = cut runs at two bases),
the reduced reads are run through scorer_ablation.py, and the truth is always computed from the ORIGINAL read lengths
(--truth-fasta), because the truth is a property of the reads, not of the reduced text.

  python3 evaluation/reduction_study.py run --cpp-bin ./lexichash --manifest m.tsv --out-dir evaluation/results/reductions \
          [--modes raw hpc cap2] [--seeds 1 2 3] [--alphas 5] [--only LABEL]
  python3 evaluation/reduction_study.py summary --out-dir evaluation/results/reductions [--group-by-prefix]

Manifest: tab-separated, one data set per line, no header:  label <TAB> fasta <TAB> ground_truth [<TAB> group]
(`group` is a free tag used by the summary, e.g. nctc, sim_q0, sim_q80, hifi, ont, pfal.)
`run` writes <out-dir>/<label>__<mode>.csv and ..._summary.csv, skips files that exist, and keeps the reduced FASTA only while it runs.
Scorers kept in the summary: maxy, expdecay(0.1, top 100) [default], expdecay(0.02, all) [candidate], meantop(100), count_ge(14).
"""
import argparse
import os
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
KEEP = [("maxy", "nan"), ("expdecay", "decay=0.1,top_k=100"), ("expdecay", "decay=0.02,top_k=all"), ("meantop", "top_k=100"), ("count_ge", "t=14")]
SHORT = {("maxy", "nan"): "maxy", ("expdecay", "decay=0.1,top_k=100"): "expdecay_0.1_top100", ("expdecay", "decay=0.02,top_k=all"): "expdecay_0.02_all",
         ("meantop", "top_k=100"): "mean_top100", ("count_ge", "t=14"): "count_y14"}
METRICS = ["auprc", "auroc", "p_at_r80", "r_at_p90", "recall_scored"]


def read_manifest(path):
    rows = []
    for line in open(path):
        line = line.rstrip("\n")
        if not line or line.startswith("#"):
            continue
        p = line.split("\t")
        assert len(p) >= 3, "manifest line needs label, fasta, ground truth: %r" % line
        rows.append(dict(label=p[0], fasta=p[1], gt=p[2], group=p[3] if len(p) > 3 else ""))
    return rows


def cmd_run(a):
    os.makedirs(a.out_dir, exist_ok=True)
    for ds in read_manifest(a.manifest):
        if a.only and ds["label"] not in a.only:
            continue
        for mode in a.modes:
            out = os.path.join(a.out_dir, "%s__%s" % (ds["label"], mode))
            if os.path.exists(out + "_summary.csv"):
                print("skip", out)
                continue
            with tempfile.TemporaryDirectory() as tmp:
                fa = ds["fasta"]
                if mode != "raw":
                    fa = os.path.join(tmp, "reduced.fasta")
                    subprocess.run([sys.executable, os.path.join(HERE, "reduce_reads.py"), "--in", ds["fasta"], "--mode", mode, "--out", fa,
                                    "--stats", out + "_reduction_stats.tsv"], check=True)
                cmd = [sys.executable, os.path.join(HERE, "scorer_ablation.py"), "--cpp-bin", a.cpp_bin, "--fasta", fa, "--truth-fasta", ds["fasta"],
                       "--gt", ds["gt"], "--seeds"] + [str(s) for s in a.seeds] + ["--alphas"] + [str(x) for x in a.alphas] + \
                      ["--rc-seeds", "--n-hash", str(a.n_hash), "--out", out]
                if a.no_all_pairs:
                    cmd.append("--no-all-pairs")
                print(" ".join(cmd), flush=True)
                subprocess.run(cmd, check=True)
                # the tag file lets the summary know the group
                open(out + "_group.txt", "w").write(ds["group"])


def load_all(out_dir):
    frames = []
    for f in sorted(os.listdir(out_dir)):
        if not f.endswith("__raw.csv") and not f.endswith("__hpc.csv") and not (f.endswith(".csv") and "__cap" in f):
            continue
        if f.endswith("_summary.csv"):
            continue
        label, mode = f[:-4].split("__")
        d = pd.read_csv(os.path.join(out_dir, f))
        d["params"] = d["params"].astype(str)
        d = d[[(s, p) in KEEP for s, p in zip(d.scorer, d.params)]].copy()
        d["scorer"] = [SHORT[(s, p)] for s, p in zip(d.scorer, d.params)]
        d["label"], d["mode"] = label, mode
        gf = os.path.join(out_dir, "%s__%s_group.txt" % (label, mode))
        d["group"] = open(gf).read() if os.path.exists(gf) else ""
        frames.append(d)
    return pd.concat(frames, ignore_index=True)


def cmd_summary(a):
    d = load_all(a.out_dir)
    L = ["# E3: homopolymer reductions", "",
         "Gain = metric(reduced) minus metric(raw) on the same data set, same mask seeds; truth from original read lengths. "
         "Pools: `all_pairs` (every pair scored) and `pipeline_a*` (candidates from the C++ pipeline). Setting: single strand (no_rc).", ""]
    key = ["group", "label", "pool", "scorer", "seed"]
    raw = d[d["mode"] == "raw"].set_index(key)
    rows = []
    for mode in sorted(set(d["mode"]) - {"raw"}):
        r = d[d["mode"] == mode].set_index(key)
        common = r.index.intersection(raw.index)
        for m in METRICS:
            diff = (r.loc[common, m] - raw.loc[common, m]).rename("gain").reset_index()
            diff["metric"], diff["mode"] = m, mode
            rows.append(diff)
    g = pd.concat(rows, ignore_index=True)
    g.to_csv(os.path.join(a.out_dir, "gains_long.csv"), index=False)
    for m in ("auprc", "p_at_r80"):
        for pool_prefix in ("all_pairs", "pipeline"):
            sub = g[(g.metric == m) & g.pool.str.startswith(pool_prefix) & (g.scorer.isin(["expdecay_0.1_top100", "maxy", "expdecay_0.02_all"]))]
            if sub.empty:
                continue
            per = sub.groupby(["group", "mode", "scorer", "label"]).gain.mean().reset_index()
            t = per.groupby(["group", "mode", "scorer"]).gain.agg(["mean", "min", "max", "count"]).reset_index()
            L += ["## Gain in %s, pool %s" % (m, pool_prefix), "", "| group | reduction | scorer | mean gain | min | max | data sets |", "|---|---|---|---|---|---|---|"]
            for _, r in t.iterrows():
                L.append("| %s | %s | %s | %+.4f | %+.4f | %+.4f | %d |" % (r["group"], r["mode"], r["scorer"], r["mean"], r["min"], r["max"], r["count"]))
            L.append("")
    # absolute values per group for the default scorer
    ab = d[(d.scorer == "expdecay_0.1_top100") & d.pool.str.startswith("all_pairs")].groupby(["group", "mode"])[["auprc", "p_at_r80", "recall_scored"]].mean().reset_index()
    L += ["## Absolute values, default scorer, pool all_pairs (mean over data sets and seeds)", "", "| group | reduction | AUPRC | precision at 80% recall | recall scored |", "|---|---|---|---|---|"]
    for _, r in ab.iterrows():
        L.append("| %s | %s | %.4f | %.4f | %.4f |" % (r["group"], r["mode"], r["auprc"], r["p_at_r80"], r["recall_scored"]))
    open(os.path.join(a.out_dir, "reductions_summary.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--cpp-bin", required=True)
    r.add_argument("--manifest", required=True)
    r.add_argument("--out-dir", required=True)
    r.add_argument("--modes", nargs="+", default=["raw", "hpc", "cap2"])
    r.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    r.add_argument("--alphas", type=float, nargs="+", default=[5])
    r.add_argument("--only", nargs="*", default=None)
    r.add_argument("--no-all-pairs", action="store_true")
    r.add_argument("--n-hash", type=int, default=500)
    s = sub.add_parser("summary")
    s.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    cmd_run(a) if a.cmd == "run" else cmd_summary(a)


if __name__ == "__main__":
    main()
