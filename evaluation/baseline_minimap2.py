#!/usr/bin/env python3
"""minimap2 all-against-all overlap baseline, on the same reads, ground truth and metrics as the LexicHash runs.

For each data set:
  * minimap2 -x <preset> -t T reads.fasta reads.fasta  (presets ava-ont and ava-pb by default; no base-level alignment)
  * by default only same-strand PAF lines are kept (--strands fwd): the NCTC DALIGNER ground truth lists same-strand
    overlaps only (on NCTC1080, 3,778 of the 4,176 pairs minimap2 finds that the truth lacks are opposite-strand), and the
    LexicHash NCTC numbers compared are without reverse complements; --strands both is reported as well
  * a pair's score is the largest number of matching bases (PAF column 10) over its PAF lines, either strand;
    pairs minimap2 does not report score 0. Two more scores are evaluated: the chaining score (tag s1) and an estimate
    of the ground-truth alignment fraction from the PAF coordinates, theta_est = ov / (l1 + l2 - ov) with ov the mean of
    the query and target spans (the truth uses theta = a / (l1 + l2 - a) >= 0.2, so this score ranks by the same quantity).
  * metrics over all C(n, 2) pairs, theta >= 0.2 (evaluation/lh_eval.py), and the same metrics on the 5n best-scored
    pairs (pool top_5n, the size of the LexicHash pipeline_a5 pool), plus precision and recall of the reported set.
  * wall time, CPU time and peak memory (maxrss) of the minimap2 process (os.wait4).
With --lexichash-bin the LexicHash C++ binary is also timed on the same reads (500 masks, alpha 5, both strands, seed 1,
same thread count) so that run times and memory are measured on the same machine; its accuracy is taken from the
existing 41-set runs (evaluation/results/nctc41_aqua) in `summary`.

  python3 evaluation/baseline_minimap2.py run --minimap2 minimap2 --fasta reads.fasta --gt gt.txt --name NCTC1080 \
      [--presets ava-ont ava-pb] [--threads 1] [--lexichash-bin lexichash] --out results/baselines/runs/NCTC1080.csv
  python3 evaluation/baseline_minimap2.py summary --runs results/baselines/runs \
      --lexichash-long results/nctc41_aqua/multi_dataset_long.csv --minhash results/minhash_nctc41/runs --out results/baselines/summary
"""
import argparse
import csv
import glob
import os
import subprocess
import sys
import tempfile
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lh_eval as E  # noqa: E402


def timed(cmd, stdout_path=None):
    """Run cmd; return (returncode, wall_s, cpu_s, maxrss_mb). maxrss from os.wait4 (KB on Linux, bytes on macOS)."""
    out = open(stdout_path, "w") if stdout_path else subprocess.DEVNULL
    t0 = time.time()
    p = subprocess.Popen(cmd, stdout=out, stderr=subprocess.PIPE)
    _, status, ru = os.wait4(p.pid, 0)
    wall = time.time() - t0
    if stdout_path:
        out.close()
    err = p.stderr.read().decode(errors="replace")
    p.stderr.close()
    rc = os.waitstatus_to_exitcode(status)
    if rc != 0:
        raise RuntimeError("command failed (%d): %s\n%s" % (rc, " ".join(cmd), err[-600:]))
    rss = ru.ru_maxrss / (1024.0 * 1024.0 if sys.platform == "darwin" else 1024.0)
    return wall, ru.ru_utime + ru.ru_stime, rss


def read_names(fasta):
    """First word of each header, in file order (what minimap2 reports as the read name)."""
    names = []
    with open(fasta) as fh:
        for line in fh:
            if line.startswith(">") or line.startswith("@"):
                names.append(line[1:].split()[0])
    return names


def paf_scores(paf, index, fwd_only=False):
    """dict {(i, j): (max matching bases, max chaining score, max theta_est)} over PAF lines, i < j, self-hits dropped."""
    best = {}
    with open(paf) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            i, j = index[p[0]], index[p[5]]
            if i == j or (fwd_only and p[4] != "+"):
                continue
            key = (i, j) if i < j else (j, i)
            m = float(p[9])
            s1 = 0.0
            for t in p[12:]:
                if t.startswith("s1:i:"):
                    s1 = float(t[5:])
            l1, l2 = float(p[1]), float(p[6])
            ov = 0.5 * ((float(p[3]) - float(p[2])) + (float(p[8]) - float(p[7])))
            th = ov / (l1 + l2 - ov) if l1 + l2 - ov > 0 else 0.0
            a, b, c = best.get(key, (0.0, 0.0, 0.0))
            best[key] = (max(a, m), max(b, s1), max(c, th))
    return best


def metric_rows(scores, y, n):
    """Rows for pools all_pairs and top_5n, plus set precision/recall of the reported pairs."""
    s = np.zeros(n * (n - 1) // 2)
    for (i, j), v in scores.items():
        s[E.pair_index(i, j, n)] = v
    out = []
    m = E.evaluate_arrays(s, y)
    rep = s > 0
    m["set_precision"] = float(y[rep].sum() / max(1, rep.sum()))
    m["set_recall"] = m["recall_scored"]
    out.append(("all_pairs", m))
    k = 5 * n
    keep = E.top_indices(s, k)
    s5 = np.zeros_like(s)
    s5[keep] = s[keep]
    m5 = E.evaluate_arrays(s5, y)
    m5["set_precision"] = float(y[keep][s[keep] > 0].sum() / max(1, (s[keep] > 0).sum()))
    m5["set_recall"] = m5["recall_scored"]
    out.append(("top_5n", m5))
    return out


def cmd_run(a):
    names = read_names(a.fasta)
    index = {nm: i for i, nm in enumerate(names)}
    if len(index) != len(names):
        raise SystemExit("read names are not unique in %s" % a.fasta)
    n = len(names)
    lens = E.read_lengths(a.fasta)
    y = E.true_pair_labels(E.load_true_pairs(a.gt, lens), n)
    rows = []
    with tempfile.TemporaryDirectory() as wd:
        for preset in a.presets:
            paf = os.path.join(wd, preset + ".paf")
            wall, cpu, rss = timed([a.minimap2, "-x", preset, "-t", str(a.threads), a.fasta, a.fasta], paf)
            for strands in a.strands:
                best = paf_scores(paf, index, fwd_only=(strands == "fwd"))
                for score_name, col in (("matches", 0), ("chain_s1", 1), ("theta_est", 2)):
                    sc = {k: v[col] for k, v in best.items()}
                    for pool, m in metric_rows(sc, y, n):
                        rows.append(dict(dataset=a.name, method="minimap2 " + preset, strands=strands, score=score_name, pool=pool,
                                     threads=a.threads, wall_s=round(wall, 3), cpu_s=round(cpu, 3), maxrss_mb=round(rss, 1),
                                     n_reads=n, **m))
        if a.lexichash_bin:
            out = os.path.join(wd, "lh")
            os.makedirs(out)
            cmd = [a.lexichash_bin, "--out", out, "--fasta", a.fasta, "--n_hash", "500", "--alpha", "5",
                   "--n_cpu", str(a.threads), "--max_k", "32", "--min_k", "14", "--seed", "1",
                   "--mask_file", os.path.join(wd, "masks.txt")]
            wall, cpu, rss = timed(cmd)
            rows.append(dict(dataset=a.name, method="LexicHash C++ (timing only)", score="", pool="pipeline_a5",
                             threads=a.threads, wall_s=round(wall, 3), cpu_s=round(cpu, 3), maxrss_mb=round(rss, 1), n_reads=n))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        if r.get("pool") in ("all_pairs", "pipeline_a5") and r.get("score") in ("matches", "theta_est", "") and r.get("strands", "fwd") == "fwd":
            print("%s %-28s %-9s auprc=%s wall=%.2fs rss=%.0fMB" % (a.name, r["method"], r.get("score", ""), ("%.3f" % r["auprc"]) if "auprc" in r else "-",
                                                               r["wall_s"], r["maxrss_mb"]))


def paired(dvals, label):
    d = np.asarray(dvals)
    rng = np.random.default_rng(0)
    boots = [rng.choice(d, len(d)).mean() for _ in range(5000)]
    return "| %s | %+.3f | %+.3f to %+.3f | %d of %d |" % (label, d.mean(), np.percentile(boots, 2.5), np.percentile(boots, 97.5),
                                                          int((d > 0).sum()), len(d))


def cmd_summary(a):
    import pandas as pd
    runs = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(a.runs, "*.csv")))], ignore_index=True)
    mm = runs[runs.method.str.startswith("minimap2")]
    lh_t = runs[runs.method.str.startswith("LexicHash")]
    lh = pd.read_csv(a.lexichash_long)
    lines = ["# Baselines on the NCTC data sets: minimap2 all-against-all, MinHash and LexicHash", "",
             "Same reads, same DALIGNER ground truth, theta >= 0.2, all C(n, 2) pairs (unscored = 0). "
             "minimap2 2.31 without base-level alignment; pair score = largest number of matching bases (PAF column 10). "
             "LexicHash accuracy: mean over 3 mask seeds (strand-aware, 500 masks) from evaluation/results/nctc41_aqua. "
             "Run times: %d thread(s), one machine (the sandbox: 2 cores, x86-64), LexicHash C++ = sketch + pair stage at alpha 5." % int(runs.threads.iloc[0]),
             "", "Data sets: %d." % mm.dataset.nunique(), ""]
    lines += ["## Mean over data sets", "", "| method | pool | AUPRC | AUROC | precision at n_true | reported pairs (all pools) | set precision | set recall |",
              "|---|---|---|---|---|---|---|---|"]
    ds = sorted(mm.dataset.unique())
    for (meth, score), g in mm.groupby(["method", "score"]):
        for pool in ("all_pairs", "top_5n"):
            h = g[g.pool == pool]
            lines.append("| %s (%s) | %s | %.3f | %.3f | %.3f | %.0f | %.3f | %.3f |" % (
                meth, score, pool, h.auprc.mean(), h.auroc.mean(), h.precision_at_n_true.mean(), h.n_scored.mean(),
                h.set_precision.mean(), h.set_recall.mean()))
    lhs = lh[lh.dataset.isin(ds)]
    for (pool, scorer), g in lhs.groupby(["pool", "scorer"]):
        if scorer not in ("maxy", "expdecay(0.1,100)", "mean_top(100)", "meantop(100)") and not scorer.startswith("mean"):
            continue
        lines.append("| LexicHash %s | %s | %.3f | %.3f | %.3f | | | |" % (scorer, pool, g.auprc.mean(), g.auroc.mean(), g.precision_at_n_true.mean()))
    if a.minhash:
        mh = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(a.minhash, "*.csv")))], ignore_index=True)
        mh = mh[mh.dataset.isin(ds)] if "dataset" in mh.columns else mh
        kcol = "k" if "k" in mh.columns else None
        if kcol:
            for (k, pool), g in mh.groupby([kcol, "pool"]):
                gm = g.groupby("dataset")[["auprc", "auroc", "precision_at_n_true"]].mean()
                lines.append("| MinHash k=%s | %s | %.3f | %.3f | %.3f | | | |" % (k, pool, gm.auprc.mean(), gm.auroc.mean(), gm.precision_at_n_true.mean()))
    lines += ["", "## Paired AUPRC difference, LexicHash minus minimap2 ava-ont (matches), all pairs, over data sets", "",
              "| LexicHash scorer (all_pairs) | mean | 95 % bootstrap interval | LexicHash better on |", "|---|---|---|---|"]
    m0 = mm[(mm.method == "minimap2 ava-ont") & (mm.score == "matches") & (mm.pool == "all_pairs")].set_index("dataset").auprc
    for scorer, g in lhs[lhs.pool == "all_pairs"].groupby("scorer"):
        g = g.set_index("dataset").auprc.reindex(m0.index).dropna()
        if len(g):
            lines.append(paired((g - m0.reindex(g.index)).values, scorer))
    if len(lh_t):
        lines += ["", "## Run time and memory per data set (median over data sets)", "",
                  "| method | wall s | CPU s | peak memory MB |", "|---|---|---|---|"]
        rt = runs.drop_duplicates(["dataset", "method"])
        for meth, g in rt.groupby("method"):
            lines.append("| %s | %.2f | %.2f | %.0f |" % (meth, g.wall_s.median(), g.cpu_s.median(), g.maxrss_mb.median()))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    runs.to_csv(a.out + "_long.csv", index=False)
    with open(a.out + ".md", "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--minimap2", default="minimap2")
    r.add_argument("--fasta", required=True)
    r.add_argument("--gt", required=True)
    r.add_argument("--name", required=True)
    r.add_argument("--presets", nargs="+", default=["ava-ont", "ava-pb"])
    r.add_argument("--threads", type=int, default=1)
    r.add_argument("--strands", nargs="+", default=["fwd", "both"], choices=["fwd", "both"],
                   help="fwd: keep only same-strand PAF lines (the NCTC DALIGNER truth lists same-strand overlaps only, and the "
                        "LexicHash NCTC runs compared are without reverse complements); both: every line")
    r.add_argument("--lexichash-bin", default=None)
    r.add_argument("--out", required=True)
    s = sub.add_parser("summary")
    s.add_argument("--runs", required=True)
    s.add_argument("--lexichash-long", required=True)
    s.add_argument("--minhash", default=None)
    s.add_argument("--out", required=True)
    a = ap.parse_args()
    cmd_run(a) if a.cmd == "run" else cmd_summary(a)


if __name__ == "__main__":
    main()
