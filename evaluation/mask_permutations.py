#!/usr/bin/env python3
"""Mask-permutation experiment: 4 cyclic base orders per mask position (current) against any of the 24 orders.

A LexicHash mask gives every position an order of the four bases. The current code allows only the 4 cyclic orders
(rank of base b = (b - m) mod 4, m in 0..3). The C++ program now also reads mask files with any of the 24 orders per position
(4 digits per position; see load_masks in mycode/lexic_hash.cpp). Arms, all with 500 masks, max_k 32, min_k 14, alpha 5, no rc:
  cyclic          current masks: m drawn uniformly from 0..3 per position (end-of-read padding m ^ 3, as in the original code)
  cyclic_permfmt  the SAME orders written in the permutation format: differs from `cyclic` only in the padding base, which becomes
                  the last-ranked base (isolates the padding fix)
  perm24          orders drawn uniformly from all 24 per position
Masks come from numpy RandomState(seed) (cyclic) and RandomState(10000 + seed) (perm24); seeds 1, 2, 3.
Per set and seed: AUPRC/AUROC for maxy (original), expdecay (decay 0.1, top 100), mean100 (mean of the 100 largest y), on the
alpha 5 candidate pool of the C++ program (pipeline_a5) and on all pairs with max y >= 14 (all_pairs); the same functions as
multiscale_equal_budget.py. Match-length distributions: y over all 500 masks for every true pair and for 20,000 random pairs
(fixed sample; false pairs among them), as histograms y = 0..32.

Usage:
  python3 evaluation/mask_permutations.py run --cpp-bin BIN --fasta-dir DIR --gt-dir DIR --out OUT [--seeds 1 2 3]
        [--arms cyclic cyclic_permfmt perm24] [--part 0 --of 2]
  python3 evaluation/mask_permutations.py summary --out OUT
FASTA files NAME_reads.fasta(.gz), truth NAME.txt (0-based). Finished (set, seed, arm) rows are skipped on a rerun.
"""
import argparse
import glob
import itertools
import os
import sys
import tempfile
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lh_eval as E  # noqa: E402
import scorer_ablation as SA  # noqa: E402
import multiscale_equal_budget as MS  # noqa: E402

H, K = 500, 32
ARMS = ["cyclic", "cyclic_permfmt", "perm24"]
PERMS = [tuple(p) for p in itertools.permutations(range(4))]
CYCLIC = [PERMS.index(tuple((m + r) % 4 for r in range(4))) for m in range(4)]
N_RANDOM_PAIRS = 20000


def write_masks(path, arm, seed):
    if arm in ("cyclic", "cyclic_permfmt"):
        m = np.random.RandomState(seed).randint(4, size=(H, K))
        with open(path, "w") as fh:
            for row in m:
                if arm == "cyclic":
                    fh.write("".join(str(x) for x in row) + "\n")
                else:
                    fh.write("".join("".join(str(b) for b in PERMS[CYCLIC[x]]) for x in row) + "\n")
    else:
        p = np.random.RandomState(10000 + seed).randint(24, size=(H, K))
        with open(path, "w") as fh:
            for row in p:
                fh.write("".join("".join(str(b) for b in PERMS[x]) for x in row) + "\n")


def find_fasta(fdir, name):
    for ext in (".fasta", ".fasta.gz", ".fa", ".fa.gz"):
        f = os.path.join(fdir, name + "_reads" + ext)
        if os.path.exists(f):
            return f
    return None


def hist(y):
    return np.bincount(y.ravel().astype(np.int64), minlength=K + 1)[:K + 1]


def run_set(binary, fasta, gt, name, seeds, arms, outdir):
    lens = E.read_lengths(fasta)
    n = len(lens)
    true_pairs = E.load_true_pairs(gt, lens, E.THETA)
    y_true = E.true_pair_labels(true_pairs, n)
    gt_top = SA.load_gt_top_idx(gt, n, 1000)
    iu_all, ju_all = np.triu_indices(n, k=1)
    tidx = np.flatnonzero(y_true)
    ridx = np.random.RandomState(12345).choice(len(iu_all), size=min(N_RANDOM_PAIRS, len(iu_all)), replace=False)
    ridx_false = ridx[y_true[ridx] == 0]
    run_csv = os.path.join(outdir, "runs", name + ".csv")
    hist_csv = os.path.join(outdir, "hist", name + ".csv")
    done = set()
    if os.path.exists(run_csv):
        d = pd.read_csv(run_csv)
        done = set(zip(d.seed, d.arm))
    for seed in seeds:
        for arm in arms:
            if (seed, arm) in done:
                continue
            t0 = time.time()
            with tempfile.TemporaryDirectory() as wd:
                mf = os.path.join(wd, "m.txt")
                write_masks(mf, arm, seed)
                o = SA.run_cpp(binary, fasta, wd, H, seed, 5, mf, "r", rc=False)
                S = SA.read_sketches(os.path.join(o, "sketches.txt"))
                cands = SA.read_pairs(os.path.join(o, "pairwise_results.txt"))
            assert S.shape == (n, H), S.shape
            Y, iu, ju, npairs = MS.y_kept(S, n)
            pidx = E.pair_index(iu, ju, n)
            cidx = np.unique(E.pair_index(np.array([min(c[0], c[1]) for c in cands]), np.array([max(c[0], c[1]) for c in cands]), n))
            in_pool = np.isin(pidx, cidx)
            rows = []
            sc = MS.scores(Y, [(H, K)])
            for scorer, v in sc.items():
                for pool, sel in (("all_pairs", np.ones(len(pidx), bool)), ("pipeline_a5", in_pool)):
                    full = np.zeros(npairs, dtype=np.float64)
                    full[pidx[sel]] = v[sel]
                    met = SA.evaluate_scores(full, y_true, gt_top)
                    rows.append(dict(dataset=name, seed=seed, arm=arm, scorer=scorer, pool=pool, n_true_pairs=int(y_true.sum()),
                                     true_in_prefilter=int(y_true[pidx].sum()), true_in_pool=int(y_true[pidx[in_pool]].sum()),
                                     n_kept=len(pidx), **met))
            yt = SA.prefix_len(S[iu_all[tidx]] ^ S[ju_all[tidx]])
            yf = SA.prefix_len(S[iu_all[ridx_false]] ^ S[ju_all[ridx_false]])
            hrows = []
            for label, y in (("true", yt), ("false", yf)):
                h = hist(y)
                hrows.append(dict(dataset=name, seed=seed, arm=arm, label=label, n_pairs=len(y), mean_y=float(y.mean()),
                                  mean_max_y=float(y.max(axis=1).mean()), **{"y%d" % i: int(c) for i, c in enumerate(h)}))
            for path, rr in ((run_csv, rows), (hist_csv, hrows)):
                df = pd.DataFrame(rr)
                df.to_csv(path, mode="a", header=not os.path.exists(path), index=False)
            print("%s seed %d %s: true %d, kept %d, mean y true %.2f false %.2f, in %.0f s" % (
                name, seed, arm, int(y_true.sum()), len(pidx), hrows[0]["mean_y"], hrows[1]["mean_y"], time.time() - t0), flush=True)


def cmd_run(a):
    os.makedirs(os.path.join(a.out, "runs"), exist_ok=True)
    os.makedirs(os.path.join(a.out, "hist"), exist_ok=True)
    names = sorted(os.path.basename(g)[:-4] for g in glob.glob(os.path.join(a.gt_dir, "*.txt")))
    names = [nm for i, nm in enumerate(names) if i % a.of == a.part]
    for nm in names:
        fa = find_fasta(a.fasta_dir, nm)
        if fa is None:
            print("no FASTA for", nm, flush=True)
            continue
        run_set(os.path.abspath(a.cpp_bin), fa, os.path.join(a.gt_dir, nm + ".txt"), nm, a.seeds, a.arms, a.out)


def boot_ci(d, rng, n=10000):
    m = rng.choice(d, size=(n, len(d)), replace=True).mean(axis=1)
    return np.percentile(m, [2.5, 97.5])


def cmd_summary(a):
    runs = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(a.out, "runs", "*.csv")))], ignore_index=True)
    hists = pd.concat([pd.read_csv(f, dtype={"label": str}) for f in sorted(glob.glob(os.path.join(a.out, "hist", "*.csv")))],
                      ignore_index=True)  # dtype: pandas would read the labels "true"/"false" as booleans
    rng = np.random.RandomState(0)
    arms = [x for x in ARMS if x in set(runs.arm)]
    seeds_of = {ar: sorted(runs[runs.arm == ar].seed.unique().tolist()) for ar in arms}
    per = runs.groupby(["dataset", "arm", "scorer", "pool"], as_index=False)[["auprc", "auroc"]].mean()
    per.to_csv(os.path.join(a.out, "per_dataset.csv"), index=False)

    def cyc_on(seeds):  # cyclic baseline restricted to the seeds an arm was run with, so every difference is paired by seed
        r = runs[(runs.arm == "cyclic") & runs.seed.isin(seeds)]
        return r.groupby(["dataset", "scorer", "pool"], as_index=False)[["auprc"]].mean()

    L = ["# Mask permutations: 4 cyclic orders against all 24", "",
         "%d data sets, 500 masks, max_k 32, min_k 14, alpha 5, no rc. Seeds: %s. AUPRC averaged over seeds per data set, then over "
         "data sets; each difference uses the cyclic arm on the same seeds as the other arm, paired by data set; 95%% bootstrap "
         "interval over data sets (10,000 resamples)." % (
             runs.dataset.nunique(), "; ".join("%s %s" % (ar, seeds_of[ar]) for ar in arms)), ""]
    for pool in ("pipeline_a5", "all_pairs"):
        L += ["## Pool %s" % pool, "", "| Scorer | " + " | ".join("%s (seeds %s)" % (ar, ",".join(map(str, seeds_of[ar]))) for ar in arms)
              + " |", "|---|" + "---|" * len(arms)]
        for scorer in ("maxy", "expdecay", "mean100"):
            s = per[(per.pool == pool) & (per.scorer == scorer)]
            L.append("| %s | " % scorer + " | ".join("%.4f" % s[s.arm == ar].auprc.mean() for ar in arms) + " |")
        L += ["", "| Scorer | Difference (same seeds) | Mean | 95% interval | Better on |", "|---|---|---|---|---|"]
        for scorer in ("maxy", "expdecay", "mean100"):
            for arm in arms[1:]:
                c = cyc_on(seeds_of[arm])
                c = c[(c.pool == pool) & (c.scorer == scorer)].set_index("dataset").auprc
                o = per[(per.pool == pool) & (per.scorer == scorer) & (per.arm == arm)].set_index("dataset").auprc
                d = (o - c).dropna().values
                lo, hi = boot_ci(d, rng)
                L.append("| %s | %s - cyclic (seeds %s) | %+.4f | %+.4f to %+.4f | %d of %d |" % (
                    scorer, arm, ",".join(map(str, seeds_of[arm])), d.mean(), lo, hi, (d > 0).sum(), len(d)))
        L.append("")
    L += ["## Match lengths (all 500 masks; true pairs, and false pairs among 20,000 random pairs; each arm over its own seeds)", "",
          "| Arm | Pairs | Mean y | Mean max y | Share of y >= 14 |", "|---|---|---|---|---|"]
    ycols = ["y%d" % i for i in range(K + 1)]
    for arm in arms:
        for label in ("true", "false"):
            h = hists[(hists.arm == arm) & (hists.label == label)]
            tot = h[ycols].sum()
            share14 = tot[["y%d" % i for i in range(14, K + 1)]].sum() / tot.sum()
            L.append("| %s | %s | %.3f | %.2f | %.4f |" % (arm, label, h.mean_y.mean(), h.mean_max_y.mean(), share14))
    L.append("")
    sep = hists.pivot_table(index=["dataset", "seed", "arm"], columns="label", values="mean_y").reset_index()
    sep["gap"] = sep["true"] - sep["false"]
    g = sep.pivot_table(index=["dataset", "seed"], columns="arm", values="gap")
    for arm in arms[1:]:
        d = (g[arm] - g["cyclic"]).dropna().groupby(level="dataset").mean().values   # paired by data set and seed
        lo, hi = boot_ci(d, rng)
        L.append("Gap in mean y (true minus false), %s minus cyclic: %+.4f (%+.4f to %+.4f), larger on %d of %d data sets." % (
            arm, d.mean(), lo, hi, (d > 0).sum(), len(d)))
    hists.groupby(["arm", "label"])[ycols].sum().to_csv(os.path.join(a.out, "match_length_hist.csv"))
    open(os.path.join(a.out, "mask_permutations_summary.md"), "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--cpp-bin", required=True)
    r.add_argument("--fasta-dir", required=True)
    r.add_argument("--gt-dir", required=True)
    r.add_argument("--out", required=True)
    r.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    r.add_argument("--arms", nargs="+", default=ARMS, choices=ARMS)
    r.add_argument("--part", type=int, default=0)
    r.add_argument("--of", type=int, default=1)
    s = sub.add_parser("summary")
    s.add_argument("--out", required=True)
    a = ap.parse_args()
    cmd_run(a) if a.cmd == "run" else cmd_summary(a)


if __name__ == "__main__":
    main()
