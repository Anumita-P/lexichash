#!/usr/bin/env python3
"""Equal-budget multi-scale test on the NCTC sets (resolve-list item 10, second part).

Question: if the same 500 masks are spent on several scales (maximum match lengths) instead of one, does LexicHash rank read pairs better?
The earlier test (`multiscale_eval.py`, NCTC1080) compared 2,300 masks against 500, so a gain could simply be "more masks".

How the scales are made. A sketch of scale K is the K-base prefix of the lexicographically first substring under the mask, so the sketch of
scale K of a mask equals the first K bases of its scale-32 sketch. Hence the match length at scale K is min(y32, K) for every mask. The
C++ program is run once per data set and seed (500 masks, K = 32, alpha 5) and every configuration is a function of that y matrix:
each group of masks is capped at the K of its scale. (Checked on NCTC1080 against C++ runs with --max_k 16 and 24 and the first K
positions of the same masks: k=24 identical for 1,243,009 mask-pair values, k=16 identical in 99.993 % of them; the rest are substrings at read ends.)
Scales above 32 cannot be made this way (the C++ program stops at 32); on these noisy reads they would hold almost no information.

Configurations (all with 500 masks): single scale K in 16, 20, 24, 32; two-scale mixes 250@32+250@16, 250@32+250@20, 250@32+250@24,
400@32+100@16, 100@32+400@16, 250@24+250@16; three- and four-scale mixes 167@32+167@24+166@16 and 125@32+125@24+125@20+125@16.
Scorers: maxy (the original; for mixes the maximum of the capped lengths), expdecay (decay 0.1, top 100 of y/K, so lengths of different
scales are comparable), mean100 (mean of the 100 largest y/K), mean100_raw (mean of the 100 largest capped y without dividing by K).
Pools: all_pairs (pairs with max y >= 14, the min_k of the C++ program, are scored, the rest get 0; the share of true pairs lost that way is recorded) and pipeline_a5 (only the
alpha 5 candidates of the C++ prefix-tree step, found at scale 32, are scored, as in `pair_classifier.py`).

Usage:
  python3 evaluation/multiscale_equal_budget.py run --cpp-bin lexichash --fasta-dir DIR --gt-dir DIR --out OUTDIR [--seeds 1 2 3] [--part 0 --of 2]
  python3 evaluation/multiscale_equal_budget.py summary --out OUTDIR
FASTA files are NAME_reads.fasta, truth NAME.txt (0-based).
"""
import argparse
import glob
import os
import sys
import tempfile
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lh_eval as E  # noqa: E402
import scorer_ablation as SA  # noqa: E402

H = 500
PREFILTER = 14
CONFIGS = {}
for _k in (16, 20, 24, 32):
    CONFIGS["single K=%d" % _k] = [(H, _k)]
CONFIGS["250@32+250@16"] = [(250, 32), (250, 16)]
CONFIGS["250@32+250@20"] = [(250, 32), (250, 20)]
CONFIGS["250@32+250@24"] = [(250, 32), (250, 24)]
CONFIGS["400@32+100@16"] = [(400, 32), (100, 16)]
CONFIGS["100@32+400@16"] = [(100, 32), (400, 16)]
CONFIGS["250@24+250@16"] = [(250, 24), (250, 16)]
CONFIGS["167@32+167@24+166@16"] = [(167, 32), (167, 24), (166, 16)]
CONFIGS["125@32+125@24+125@20+125@16"] = [(125, 32), (125, 24), (125, 20), (125, 16)]
DECAY, TOPK = 0.1, 100


def caps_of(groups):
    c = np.concatenate([np.full(cnt, K, dtype=np.float32) for cnt, K in groups])
    assert len(c) == H
    return c


def y_kept(S, n, chunk=2000):
    """y (shared prefix length, <= 32) of all pairs; keeps the pairs with max y >= PREFILTER. Returns (Y, iu, ju, n_pairs)."""
    iu, ju = np.triu_indices(n, k=1)
    Ys, I, J = [], [], []
    for s in range(0, len(iu), chunk):
        a, b = iu[s:s + chunk], ju[s:s + chunk]
        y = SA.prefix_len(S[a] ^ S[b])
        k = y.max(axis=1) >= PREFILTER
        if k.any():
            Ys.append(y[k])
            I.append(a[k])
            J.append(b[k])
    return np.vstack(Ys), np.concatenate(I), np.concatenate(J), len(iu)


def scores(Y, groups):
    caps = caps_of(groups)
    yc = np.minimum(Y.astype(np.float32), caps[None, :])
    z = yc / caps[None, :]
    w = (1.0 - DECAY) ** np.arange(TOPK, dtype=np.float32)
    top_z = -np.sort(-z, axis=1)[:, :TOPK]
    out = {"maxy": yc.max(axis=1), "expdecay": top_z @ w, "mean100": top_z.mean(axis=1)}
    if len(groups) > 1:
        out["mean100_raw"] = (-np.sort(-yc, axis=1))[:, :TOPK].mean(axis=1)
    return out


def run_set(binary, fasta, gt, name, seeds, outdir):
    lens = E.read_lengths(fasta)
    n = len(lens)
    true_pairs = E.load_true_pairs(gt, lens, E.THETA)
    y_true = E.true_pair_labels(true_pairs, n)
    gt_top = SA.load_gt_top_idx(gt, n, 1000)
    rows = []
    for seed in seeds:
        t0 = time.time()
        with tempfile.TemporaryDirectory() as wd:
            o = SA.run_cpp(binary, fasta, wd, H, seed, 5, os.path.join(wd, "m.txt"), "r", rc=False)
            S = SA.read_sketches(os.path.join(o, "sketches.txt"))
            cands = SA.read_pairs(os.path.join(o, "pairwise_results.txt"))
        assert S.shape == (n, H), S.shape
        Y, iu, ju, npairs = y_kept(S, n)
        pidx = E.pair_index(iu, ju, n)
        cidx = np.unique(E.pair_index(np.array([min(c[0], c[1]) for c in cands]), np.array([max(c[0], c[1]) for c in cands]), n))
        in_pool = np.isin(pidx, cidx)
        n_true = int(y_true.sum())
        true_kept = int(y_true[pidx].sum())
        true_pool = int(y_true[pidx[in_pool]].sum())
        for cname, groups in CONFIGS.items():
            sc = scores(Y, groups)
            for scorer, v in sc.items():
                for pool, sel in (("all_pairs", np.ones(len(pidx), bool)), ("pipeline_a5", in_pool)):
                    full = np.zeros(npairs, dtype=np.float64)
                    full[pidx[sel]] = v[sel]
                    met = SA.evaluate_scores(full, y_true, gt_top)
                    rows.append(dict(dataset=name, seed=seed, config=cname, scorer=scorer, pool=pool, n_true_pairs=n_true,
                                     true_in_prefilter=true_kept, true_in_pool=true_pool, n_kept=len(pidx), **met))
        print("%s seed %d: %d pairs kept of %d, true %d (prefilter keeps %d, a5 pool %d) in %.0f s" % (
            name, seed, len(pidx), npairs, n_true, true_kept, true_pool, time.time() - t0), flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(outdir, "runs", name + ".csv"), index=False)


def cmd_run(a):
    os.makedirs(os.path.join(a.out, "runs"), exist_ok=True)
    names = sorted(os.path.basename(f)[:-len("_reads.fasta")] for f in glob.glob(os.path.join(a.fasta_dir, "*_reads.fasta")))
    if a.only:
        names = [x for x in names if x in a.only]
    names = names[a.part::a.of]
    binary = os.path.abspath(a.cpp_bin)
    for name in names:
        dst = os.path.join(a.out, "runs", name + ".csv")
        if os.path.exists(dst):
            print("skip", name, flush=True)
            continue
        run_set(binary, os.path.join(a.fasta_dir, name + "_reads.fasta"), os.path.join(a.gt_dir, name + ".txt"), name, a.seeds, a.out)


def boot(d, B=10000, seed=0):
    rng = np.random.default_rng(seed)
    m = len(d)
    idx = rng.integers(0, m, size=(B, m))
    bm = d[idx].mean(axis=1)
    return d.mean(), np.percentile(bm, 2.5), np.percentile(bm, 97.5)


def cmd_summary(a):
    df = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(os.path.join(a.out, "runs", "*.csv")))])
    per = df.groupby(["dataset", "pool", "config", "scorer"])[["auprc", "auroc", "top1000_overlap"]].mean().reset_index()
    nsets = per.dataset.nunique()
    lines = ["# Equal-budget multi-scale test: 500 masks per configuration, %d NCTC data sets, mean over %d mask seeds" % (nsets, df.seed.nunique()), ""]
    lost = df.drop_duplicates(["dataset", "seed"])
    lines.append("Pairs with max y < %d are not scored in `all_pairs`; they hold %.2f %% of the true pairs on average (largest loss in one data set %.2f %%). "
                 "The alpha 5 pool holds %.1f %% of the true pairs on average." % (
                     PREFILTER, 100 * (1 - (lost.true_in_prefilter / lost.n_true_pairs).mean()), 100 * (1 - (lost.true_in_prefilter / lost.n_true_pairs)).max(),
                     100 * (lost.true_in_pool / lost.n_true_pairs).mean()))
    lines.append("")
    for pool in ("pipeline_a5", "all_pairs"):
        p = per[per.pool == pool]
        piv = p.pivot_table(index="config", columns="scorer", values="auprc", aggfunc="mean")
        order = list(CONFIGS)
        piv = piv.reindex([c for c in order if c in piv.index])
        lines += ["## Pool %s: mean AUPRC over data sets" % pool, "", "| configuration | " + " | ".join(piv.columns) + " |", "|---|" + "---|" * len(piv.columns)]
        for c, r in piv.iterrows():
            lines.append("| %s | " % c + " | ".join("" if np.isnan(v) else "%.3f" % v for v in r) + " |")
        lines.append("")
        # paired differences against single K=32 with the same scorer, and against the best single scale
        lines += ["### Paired AUPRC difference (configuration minus single K=32, same scorer), bootstrap 95 %% interval over data sets, pool %s" % pool, "",
                  "| configuration | scorer | difference | 95 % interval | better on |", "|---|---|---|---|---|"]
        for c in order:
            if c == "single K=32":
                continue
            for scorer in piv.columns:
                a1 = p[(p.config == c) & (p.scorer == scorer)].set_index("dataset").auprc
                b1 = p[(p.config == "single K=32") & (p.scorer == (scorer if scorer != "mean100_raw" else "mean100"))].set_index("dataset").auprc
                if len(a1) == 0 or len(b1) == 0:
                    continue
                d = (a1 - b1.reindex(a1.index)).dropna().values
                m, lo, hi = boot(d)
                lines.append("| %s | %s | %+.4f | %+.4f to %+.4f | %d of %d |" % (c, scorer, m, lo, hi, (d > 1e-9).sum(), len(d)))
        lines.append("")
        # the fair rival of a mix is the best single scale (K=16 here), not K=32
        lines += ["### Paired AUPRC difference (mix minus single K=16, same ranking rule), pool %s" % pool,
                  "(single K=16 uses its own expdecay or mean100; `mean100_raw` of a mix is compared with `mean100` of single K=16)", "",
                  "| configuration | scorer | difference | 95 % interval | better on |", "|---|---|---|---|---|"]
        for c in order:
            if not c[0].isdigit():
                continue
            for scorer in piv.columns:
                if scorer == "maxy":
                    continue
                a1 = p[(p.config == c) & (p.scorer == scorer)].set_index("dataset").auprc
                b1 = p[(p.config == "single K=16") & (p.scorer == ("mean100" if scorer == "mean100_raw" else scorer))].set_index("dataset").auprc
                if len(a1) == 0 or len(b1) == 0:
                    continue
                d = (a1 - b1.reindex(a1.index)).dropna().values
                m, lo, hi = boot(d)
                lines.append("| %s | %s | %+.4f | %+.4f to %+.4f | %d of %d |" % (c, scorer, m, lo, hi, (d > 1e-9).sum(), len(d)))
        lines.append("")
    with open(os.path.join(a.out, "equal_budget_summary.md"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    per.to_csv(os.path.join(a.out, "equal_budget_per_dataset.csv"), index=False)
    print("\n".join(lines))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--cpp-bin", required=True)
    r.add_argument("--fasta-dir", required=True)
    r.add_argument("--gt-dir", required=True)
    r.add_argument("--out", required=True)
    r.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    r.add_argument("--part", type=int, default=0)
    r.add_argument("--of", type=int, default=1)
    r.add_argument("--only", nargs="*")
    s = sub.add_parser("summary")
    s.add_argument("--out", required=True)
    a = ap.parse_args()
    {"run": cmd_run, "summary": cmd_summary}[a.cmd](a)


if __name__ == "__main__":
    main()
