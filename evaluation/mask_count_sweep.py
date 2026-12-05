#!/usr/bin/env python3
"""Mask-count sweep: how AUPRC changes with the number of masks (100, 250, 500, 750, 1000), with nested mask sets.

run: one C++ run per data set and seed with 1000 cyclic masks (numpy RandomState(seed).randint(4, (1000, 32)); the first 500 are the
  masks of batch 25's cyclic arm), max_k 32, min_k 14, no rc. The first n columns of the sketches are the sketches of the first n
  masks, so each count is a nested subset of the next. For each n: all pairs with max y >= 14 over the n masks (the all_pairs pool;
  the alpha 5 pool of the C++ program depends on n and is measured by `timing`), scored with
    maxy      longest match (original);
    expdecay  decay 0.1 over the 100 largest y/32, mean100 = mean of the 100 largest y/32 (fixed top 100, as in the paper so far);
    expdecay_top20, mean_top20  the same over the largest 20 % of the n values (20, 50, 100, 150, 200), so 100 masks are not
              averaged over every mask.
timing: separate C++ runs with the first n masks (alpha 5) on a few data sets, seed 1: wall time, peak memory (max RSS) and the
  alpha 5 pool AUPRC.
summary: mean AUPRC per count, paired differences between counts (bootstrap over data sets), seed-to-seed spread, the gain from
  more masks split by genome GC content and by baseline AUPRC, and the timing table.

Usage:
  python3 evaluation/mask_count_sweep.py run --cpp-bin BIN --fasta-dir DIR --gt-dir DIR --out OUT [--seeds 1 2 3] [--part 0 --of 1]
  python3 evaluation/mask_count_sweep.py timing --cpp-bin BIN --fasta-dir DIR --gt-dir DIR --out OUT --sets NCTC1080 ...
  python3 evaluation/mask_count_sweep.py summary --out OUT --fasta-dir DIR
Finished (set, seed) rows are skipped on a rerun.
"""
import argparse
import glob
import gzip
import os
import subprocess
import sys
import tempfile
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lh_eval as E  # noqa: E402
import scorer_ablation as SA  # noqa: E402
import multiscale_equal_budget as MS  # noqa: E402

COUNTS = [100, 250, 500, 750, 1000]
K, HMAX, PREFILTER, DECAY = 32, 1000, 14, 0.1


def find_fasta(fdir, name):
    for ext in (".fasta", ".fasta.gz", ".fa", ".fa.gz"):
        f = os.path.join(fdir, name + "_reads" + ext)
        if os.path.exists(f):
            return f
    return None


def write_masks(path, seed, n=HMAX):
    m = np.random.RandomState(seed).randint(4, size=(HMAX, K))[:n]
    with open(path, "w") as fh:
        for row in m:
            fh.write("".join(str(x) for x in row) + "\n")


def topk_scores(Y, k):
    z = -np.sort(-(Y.astype(np.float32) / K), axis=1)[:, :k]
    w = (1.0 - DECAY) ** np.arange(z.shape[1], dtype=np.float32)
    return z @ w, z.mean(axis=1)


def all_scores(Y, n):
    ed, m100 = topk_scores(Y, 100)
    k20 = int(round(0.2 * n))
    ed20, m20 = topk_scores(Y, k20)
    return {"maxy": Y.max(axis=1).astype(np.float32), "expdecay": ed, "mean100": m100, "expdecay_top20": ed20, "mean_top20": m20}


def truth(fasta, gt):
    lens = E.read_lengths(fasta)
    n = len(lens)
    y_true = E.true_pair_labels(E.load_true_pairs(gt, lens, E.THETA), n)
    return n, y_true, SA.load_gt_top_idx(gt, n, 1000)


def run_set(binary, fasta, gt, name, seeds, outdir):
    n, y_true, gt_top = truth(fasta, gt)
    out_csv = os.path.join(outdir, "runs", name + ".csv")
    done = set(pd.read_csv(out_csv).seed) if os.path.exists(out_csv) else set()
    for seed in seeds:
        if seed in done:
            continue
        t0 = time.time()
        with tempfile.TemporaryDirectory() as wd:
            mf = os.path.join(wd, "m.txt")
            write_masks(mf, seed)
            o = SA.run_cpp(binary, fasta, wd, HMAX, seed, 5, mf, "r", rc=False)
            S = SA.read_sketches(os.path.join(o, "sketches.txt"))
        assert S.shape == (n, HMAX), S.shape
        Y, iu, ju, npairs = MS.y_kept(S, n)          # max y >= 14 over all 1000 masks: a superset of every count's pool
        rows = []
        for c in COUNTS:
            Yc = Y[:, :c]
            keep = Yc.max(axis=1) >= PREFILTER
            pidx = E.pair_index(iu[keep], ju[keep], n)
            for scorer, v in all_scores(Yc[keep], c).items():
                full = np.zeros(npairs, dtype=np.float64)
                full[pidx] = v
                met = SA.evaluate_scores(full, y_true, gt_top)
                rows.append(dict(dataset=name, seed=seed, n_masks=c, scorer=scorer, pool="all_pairs", n_true_pairs=int(y_true.sum()),
                                 true_in_pool=int(y_true[pidx].sum()), n_kept=int(keep.sum()), **met))
        pd.DataFrame(rows).to_csv(out_csv, mode="a", header=not os.path.exists(out_csv), index=False)
        r = pd.DataFrame(rows)
        m = r[r.scorer == "mean100"].set_index("n_masks").auprc
        print("%s seed %d: mean100 AUPRC %s, in %.0f s" % (name, seed, " ".join("%d:%.4f" % (c, m[c]) for c in COUNTS), time.time() - t0),
              flush=True)


def cmd_run(a):
    os.makedirs(os.path.join(a.out, "runs"), exist_ok=True)
    names = sorted(os.path.basename(g)[:-4] for g in glob.glob(os.path.join(a.gt_dir, "*.txt")))
    for i, nm in enumerate(names):
        if i % a.of != a.part:
            continue
        fa = find_fasta(a.fasta_dir, nm)
        if fa is None:
            print("no FASTA for", nm, flush=True)
            continue
        run_set(os.path.abspath(a.cpp_bin), fa, os.path.join(a.gt_dir, nm + ".txt"), nm, a.seeds, a.out)


TIMER = ("import resource,subprocess,sys,time\n"
         "t=time.time(); r=subprocess.run(sys.argv[1:],capture_output=True)\n"
         "print(r.returncode, time.time()-t, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)\n")


def cmd_timing(a):
    """C++ with the first n masks; each run in its own Python process so that max RSS belongs to that run alone."""
    out_csv = os.path.join(a.out, "timing.csv")
    os.makedirs(a.out, exist_ok=True)
    rows = []
    for nm in a.sets:
        fa = find_fasta(a.fasta_dir, nm)
        n, y_true, gt_top = truth(fa, os.path.join(a.gt_dir, nm + ".txt"))
        for c in COUNTS:
            with tempfile.TemporaryDirectory() as wd:
                mf = os.path.join(wd, "m.txt")
                write_masks(mf, 1, c)
                o = os.path.join(wd, "o")
                os.makedirs(o)  # the C++ program does not create its output folder
                cmd = [os.path.abspath(a.cpp_bin), "--out", o, "--fasta", fa, "--n_hash", str(c), "--alpha", "5", "--n_cpu",
                       str(a.n_cpu), "--max_k", str(K), "--min_k", str(PREFILTER), "--mask_file", mf, "--no_rc"]
                res = subprocess.run([sys.executable, "-c", TIMER] + cmd, capture_output=True, text=True)
                rc, wall, rss_kb = res.stdout.split()
                assert rc == "0", res.stderr
                S = SA.read_sketches(os.path.join(o, "sketches.txt"))
                cands = SA.read_pairs(os.path.join(o, "pairwise_results.txt"))
            ab = np.unique(np.array([(min(x[0], x[1]), max(x[0], x[1])) for x in cands]), axis=0)   # alpha 5 pool, each pair once
            pidx = E.pair_index(ab[:, 0], ab[:, 1], n)
            y = SA.prefix_len(S[ab[:, 0]] ^ S[ab[:, 1]])
            row = dict(dataset=nm, n_reads=n, n_masks=c, wall_s=float(wall), max_rss_mb=int(rss_kb) / 1024.0, n_pool=len(pidx),
                       true_in_pool=int(y_true[pidx].sum()), n_true_pairs=int(y_true.sum()))
            for scorer, v in all_scores(y, c).items():
                full = np.zeros(n * (n - 1) // 2)
                full[pidx] = v
                row["a5_auprc_" + scorer] = SA.evaluate_scores(full, y_true, gt_top)["auprc"]
            rows.append(row)
            print(row, flush=True)
    pd.DataFrame(rows).to_csv(out_csv, index=False)


def gc_of(fasta):
    cnt = np.zeros(256, dtype=np.int64)
    op = gzip.open if fasta.endswith(".gz") else open
    with op(fasta, "rb") as fh:
        for line in fh:
            if not line.startswith(b">"):
                cnt += np.bincount(np.frombuffer(line.strip().upper(), dtype=np.uint8), minlength=256)
    g, c, a_, t = cnt[ord("G")], cnt[ord("C")], cnt[ord("A")], cnt[ord("T")]
    return (g + c) / float(g + c + a_ + t)


def boot(d, rng, n=10000):
    m = rng.choice(d, size=(n, len(d)), replace=True).mean(axis=1)
    return np.percentile(m, [2.5, 97.5])


def cmd_summary(a):
    runs = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(a.out, "runs", "*.csv")))], ignore_index=True)
    rng = np.random.RandomState(0)
    per = runs.groupby(["dataset", "n_masks", "scorer"], as_index=False).auprc.mean()
    per.to_csv(os.path.join(a.out, "per_dataset.csv"), index=False)
    scorers = ["maxy", "expdecay", "mean100", "expdecay_top20", "mean_top20"]
    L = ["# Mask-count sweep (nested masks)", "",
         "%d data sets, seeds %s, cyclic masks, max_k 32, min_k 14, no rc, pool: all pairs with max y >= 14 over the n masks. "
         "AUPRC averaged over seeds per data set, then over data sets. The first n masks of a 1000-mask set are used for count n." % (
             runs.dataset.nunique(), sorted(runs.seed.unique().tolist())), "",
         "## Mean AUPRC", "", "| Scorer | " + " | ".join("%d masks" % c for c in COUNTS) + " |", "|---|" + "---|" * len(COUNTS)]
    for s in scorers:
        x = per[per.scorer == s].groupby("n_masks").auprc.mean()
        L.append("| %s | " % s + " | ".join("%.4f" % x[c] for c in COUNTS) + " |")
    L += ["", "## Paired differences (95 %% bootstrap interval over data sets; better on n of %d)" % runs.dataset.nunique(), "",
          "| Scorer | Comparison | Mean | 95 % interval | Better on |", "|---|---|---|---|---|"]
    piv = per.pivot_table(index=["dataset", "scorer"], columns="n_masks", values="auprc")
    for s in scorers:
        p = piv.xs(s, level="scorer")
        for lo_c, hi_c in ((100, 250), (250, 500), (500, 750), (750, 1000), (100, 500), (500, 1000)):
            d = (p[hi_c] - p[lo_c]).values
            lo, hi = boot(d, rng)
            L.append("| %s | %d minus %d | %+.4f | %+.4f to %+.4f | %d |" % (s, hi_c, lo_c, d.mean(), lo, hi, (d > 0).sum()))
    L += ["", "## Seed-to-seed spread (standard deviation of AUPRC over the 3 seeds, mean over data sets)", "",
          "| Scorer | " + " | ".join("%d" % c for c in COUNTS) + " |", "|---|" + "---|" * len(COUNTS)]
    sd = runs.groupby(["dataset", "n_masks", "scorer"]).auprc.std().reset_index()
    for s in scorers:
        x = sd[sd.scorer == s].groupby("n_masks").auprc.mean()
        L.append("| %s | " % s + " | ".join("%.4f" % x[c] for c in COUNTS) + " |")
    gc = {nm: gc_of(find_fasta(a.fasta_dir, nm)) for nm in sorted(runs.dataset.unique())}
    pd.Series(gc, name="gc").to_csv(os.path.join(a.out, "gc_content.csv"))
    L += ["", "## Gain from more masks by data-set group (mean100 and maxy)", "",
          "Groups split at the median: GC content of the reads, and AUPRC at 500 masks (same scorer).", "",
          "| Scorer | Group | Sets | AUPRC at 500 | 500 minus 100 | 1000 minus 500 |", "|---|---|---|---|---|---|"]
    from scipy.stats import spearmanr
    corr = []
    for s in ("mean100", "maxy"):
        p = piv.xs(s, level="scorer").copy()
        p["gc"] = pd.Series(gc)
        for label, col in (("GC", "gc"), ("AUPRC at 500", 500)):
            med = p[col].median()
            for part, sel in (("low", p[col] <= med), ("high", p[col] > med)):
                q = p[sel]
                L.append("| %s | %s %s (%s %.3f) | %d | %.4f | %+.4f | %+.4f |" % (
                    s, label, part, "<=" if part == "low" else ">", med, len(q), q[500].mean(), (q[500] - q[100]).mean(),
                    (q[1000] - q[500]).mean()))
        rho_gc = spearmanr(p["gc"], p[500] - p[100])
        rho_b = spearmanr(p[500], p[500] - p[100])
        corr.append("%s: Spearman correlation of the gain 500 minus 100 with GC %.2f (p %.2g), with AUPRC at 500 %.2f (p %.2g)." % (
            s, rho_gc.correlation, rho_gc.pvalue, rho_b.correlation, rho_b.pvalue))
    L += [""] + corr
    tf = os.path.join(a.out, "timing.csv")
    if os.path.exists(tf):
        t = pd.read_csv(tf)
        cols = ["wall_s", "max_rss_mb"] + [c for c in t.columns if c.startswith("a5_auprc_")]
        L += ["", "## C++ runs with n masks (alpha 5, seed 1; %s; n_cpu as run)" % ", ".join(sorted(t.dataset.unique())), "",
              "| Masks | " + " | ".join(cols) + " | true pairs in pool |", "|---|" + "---|" * (len(cols) + 1)]
        for c in COUNTS:
            q = t[t.n_masks == c]
            L.append("| %d | " % c + " | ".join("%.3f" % q[x].mean() if "auprc" in x else "%.1f" % q[x].mean() for x in cols)
                     + " | %.3f |" % (q.true_in_pool / q.n_true_pairs).mean())
    open(os.path.join(a.out, "mask_count_summary.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    for name in ("run", "timing"):
        r = sub.add_parser(name)
        r.add_argument("--cpp-bin", required=True)
        r.add_argument("--fasta-dir", required=True)
        r.add_argument("--gt-dir", required=True)
        r.add_argument("--out", required=True)
        if name == "run":
            r.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
            r.add_argument("--part", type=int, default=0)
            r.add_argument("--of", type=int, default=1)
        else:
            r.add_argument("--sets", nargs="+", required=True)
            r.add_argument("--n-cpu", type=int, default=2)
    s = sub.add_parser("summary")
    s.add_argument("--out", required=True)
    s.add_argument("--fasta-dir", required=True)
    a = ap.parse_args()
    {"run": cmd_run, "timing": cmd_timing, "summary": cmd_summary}[a.cmd](a)


if __name__ == "__main__":
    main()
