#!/usr/bin/env python3
"""E1: does LexicHash care about the error TYPE or only the total error rate? (batch 31; see evaluation/PLAN_batch31.md)

For each cell (total error e, substitution share s) and mask seed, N random sequences X_i of length L are mutated into Y_i with
evaluation/error_model.py. Everything is sketched with the C++ program (500 masks, no reverse complements). For the related pairs
(X_i, Y_i) and for NULL pairs (X_i, Y_j), j != i, the per-mask shared prefix length y is computed, then

  curve   P(y >= l) for l in 8..32, averaged over masks and related pairs (the model predicts c * (1 - e_eff)^l)
  detect  for five scorers, the true-positive rate at false-positive rates 1e-3 and 1e-4 against the null pairs, and the mean scores

The substitution share only matters if the sketch treats indels and substitutions differently; the plan (section 0) predicts it does not.

  python3 evaluation/pair_error_curves.py run --cpp-bin ./lexichash --out evaluation/results/pair_curves [--seeds 1 2 3]
  python3 evaluation/pair_error_curves.py summary --out evaluation/results/pair_curves

`run` appends to <out>_curve.csv and <out>_detect.csv and skips cells that are already there (restartable).
"""
import argparse
import os
import sys
import tempfile
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import error_model as M  # noqa: E402
import scorer_ablation as A  # noqa: E402

ERRORS = [0.02, 0.05, 0.10, 0.15, 0.20]
SUB_SHARES = [0.0, 0.2, 0.5, 1.0]
LS = [8, 10, 12, 14, 16, 20, 24, 28, 32]
SCORERS = ["maxy", "expdecay(0.1,top100)", "mean(top100)", "expdecay(0.02,all)", "count(y>=14)"]
FPRS = [1e-3, 1e-4]


def small_scorers(y):
    """y (m, H) uint8 -> dict of five score arrays."""
    ys = np.sort(y, axis=1)[:, ::-1].astype(np.float32)
    H = ys.shape[1]
    k = min(100, H)
    w100 = (0.9 ** np.arange(k)).astype(np.float32)
    wall = (0.98 ** np.arange(H)).astype(np.float32)
    return {"maxy": ys[:, 0], "expdecay(0.1,top100)": ys[:, :k] @ w100, "mean(top100)": ys[:, :k].mean(axis=1),
            "expdecay(0.02,all)": ys @ wall, "count(y>=14)": (y >= 14).sum(axis=1).astype(np.float32)}


def tpr_at_fpr(rel, null, fpr):
    thr = np.quantile(null, 1.0 - fpr, method="higher")
    return float(np.mean(rel > thr)), float(thr)


def done_cells(path):
    if not os.path.exists(path):
        return set()
    d = pd.read_csv(path)
    return set(zip(d.error.round(4), d.sub_share.round(4), d.seed))


def run_cell(binary, e, s, seed, n, length, n_hash, n_null, workdir):
    rng = np.random.default_rng(1000 * seed + int(round(e * 1000)) * 7 + int(round(s * 100)))
    X = [M.random_sequence(length, rng) for _ in range(n)]
    Y = [M.mutate(x, e, s, rng) for x in X]
    fa = os.path.join(workdir, "pairs.fasta")
    with open(fa, "w") as fh:
        for k, x in enumerate(X):
            fh.write(">x%d\n%s\n" % (k, M.decode(x)))
        for k, y in enumerate(Y):
            fh.write(">y%d\n%s\n" % (k, M.decode(y)))
    mask_file = os.path.join(workdir, "masks.txt")
    out = A.run_cpp(binary, fa, workdir, n_hash, seed, 1, mask_file, "run", rc=False)
    S = A.read_sketches(os.path.join(out, "sketches.txt"))
    assert S.shape == (2 * n, n_hash), S.shape
    y_rel = A.prefix_len(S[:n] ^ S[n:])
    i = rng.integers(0, n, size=n_null)
    j = rng.integers(0, n, size=n_null)
    j = np.where(j == i, (j + 1) % n, j)
    y_null = A.prefix_len(S[i] ^ S[n + j])
    curve = [dict(error=e, sub_share=s, seed=seed, l=l, p_rel=float((y_rel >= l).mean()), p_null=float((y_null >= l).mean())) for l in LS]
    sr, sn = small_scorers(y_rel), small_scorers(y_null)
    det = []
    for name in SCORERS:
        row = dict(error=e, sub_share=s, seed=seed, scorer=name, mean_rel=float(sr[name].mean()), mean_null=float(sn[name].mean()))
        for f in FPRS:
            row["tpr_fpr%g" % f], row["thr_fpr%g" % f] = tpr_at_fpr(sr[name], sn[name], f)
        det.append(row)
    return curve, det


def cmd_run(a):
    binary = os.path.abspath(a.cpp_bin)
    cpath, dpath = a.out + "_curve.csv", a.out + "_detect.csv"
    have = done_cells(dpath)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    for seed in a.seeds:
        for e in a.errors:
            for s in a.sub_shares:
                if (round(e, 4), round(s, 4), seed) in have:
                    continue
                t0 = time.time()
                with tempfile.TemporaryDirectory() as wd:
                    curve, det = run_cell(binary, e, s, seed, a.n, a.length, a.n_hash, a.n_null, wd)
                for rows, path in ((curve, cpath), (det, dpath)):
                    pd.DataFrame(rows).to_csv(path, mode="a", header=not os.path.exists(path), index=False)
                print("e=%.2f s=%.1f seed=%d done in %.0f s" % (e, s, seed, time.time() - t0), flush=True)


def fit_survival(curve):
    """Per cell: slope of log P(y >= l) against l for l = 10..24 -> effective per-base error e_eff = 1 - exp(slope)."""
    rows = []
    for (e, s, seed), g in curve.groupby(["error", "sub_share", "seed"]):
        g = g[(g.l >= 10) & (g.l <= 24) & (g.p_rel > 0)]
        slope = np.polyfit(g.l.values, np.log(g.p_rel.values), 1)[0]
        rows.append(dict(error=e, sub_share=s, seed=seed, e_eff=1 - np.exp(slope)))
    return pd.DataFrame(rows)


def cmd_summary(a):
    curve = pd.read_csv(a.out + "_curve.csv")
    det = pd.read_csv(a.out + "_detect.csv")
    n_seeds = det.seed.nunique()
    L = ["# E1: error type versus total error (pair level)", "",
         "Random 2,000 bp sequences mutated at total error e with substitution share s (rest split evenly into insertions and deletions); %d mask seeds; "
         "500 masks; related pairs against 100,000 unrelated pairs. Plan and decision rules: `evaluation/PLAN_batch31.md`." % n_seeds, ""]
    p14 = curve[curve.l == 14].groupby(["error", "sub_share"]).p_rel.mean().unstack()
    L += ["## Share of masks with y >= 14 (related pairs)", "", "| e \\ substitution share | " + " | ".join("%d%%" % round(100 * s) for s in p14.columns) + " |",
          "|---|" + "---|" * len(p14.columns)]
    for e, r in p14.iterrows():
        L.append("| %d%% | " % round(100 * e) + " | ".join("%.3f" % v for v in r) + " |")
    L.append("")
    fit = fit_survival(curve).groupby(["error", "sub_share"]).e_eff.mean().unstack()
    L += ["## Effective per-base error from the decay of P(y >= l), l = 10..24", "",
          "If a prefix of length l needs l error-free bases, P(y >= l) decays like (1 - e_eff)^l; e_eff above e means the selection itself is also lost.", "",
          "| e \\ substitution share | " + " | ".join("%d%%" % round(100 * s) for s in fit.columns) + " |", "|---|" + "---|" * len(fit.columns)]
    for e, r in fit.iterrows():
        L.append("| %d%% | " % round(100 * e) + " | ".join("%.3f" % v for v in r) + " |")
    L.append("")
    for name in ("expdecay(0.1,top100)", "maxy"):
        for f in FPRS:
            col = "tpr_fpr%g" % f
            t = det[det.scorer == name].groupby(["error", "sub_share"])[col].mean().unstack()
            L += ["## True-positive rate at false-positive rate %g, scorer %s" % (f, name), "",
                  "| e \\ substitution share | " + " | ".join("%d%%" % round(100 * s) for s in t.columns) + " |", "|---|" + "---|" * len(t.columns)]
            for e, r in t.iterrows():
                L.append("| %d%% | " % round(100 * e) + " | ".join("%.3f" % v for v in r) + " |")
            L.append("")
    # H1: indel-only (s = 0) minus substitution-only (s = 1) at 5, 10, 15 %
    L += ["## H1 check: indel-only minus substitution-only (paired by mask seed)", "",
          "| e | scorer | TPR@1e-4 indel-only | TPR@1e-4 sub-only | difference (mean over seeds) | difference range over seeds |", "|---|---|---|---|---|---|"]
    gate_hits = 0
    for e in (0.05, 0.10, 0.15):
        for name in ("expdecay(0.1,top100)", "maxy"):
            d = det[(det.scorer == name) & (det.error.round(4) == e)]
            a0 = d[d.sub_share == 0.0].set_index("seed")["tpr_fpr0.0001"]
            a1 = d[d.sub_share == 1.0].set_index("seed")["tpr_fpr0.0001"]
            diff = (a0 - a1).dropna()
            if diff.empty:
                continue
            L.append("| %d%% | %s | %.3f | %.3f | %+.3f | %+.3f to %+.3f |" % (round(100 * e), name, a0.mean(), a1.mean(), diff.mean(), diff.min(), diff.max()))
            if name == "expdecay(0.1,top100)" and diff.mean() <= -0.05:
                gate_hits += 1
    L += ["", "Pre-registered gate (E1 part): indel-only lower by at least 0.05 at two of three rates -> randstrobe branch opens. "
          "Rates meeting it for the default scorer: **%d of 3**." % gate_hits, ""]
    open(a.out + "_summary.md", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--cpp-bin", required=True)
    r.add_argument("--out", required=True)
    r.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    r.add_argument("--errors", type=float, nargs="+", default=ERRORS)
    r.add_argument("--sub-shares", type=float, nargs="+", default=SUB_SHARES)
    r.add_argument("--n", type=int, default=1000, help="related pairs per cell")
    r.add_argument("--length", type=int, default=2000)
    r.add_argument("--n-hash", type=int, default=500)
    r.add_argument("--n-null", type=int, default=100000)
    s = sub.add_parser("summary")
    s.add_argument("--out", required=True)
    a = ap.parse_args()
    cmd_run(a) if a.cmd == "run" else cmd_summary(a)


if __name__ == "__main__":
    main()
