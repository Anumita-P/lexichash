#!/usr/bin/env python3
"""E4: edit-tolerant match length for LexicHash sketches (batch 31; see evaluation/PLAN_batch31.md, hypothesis H3).

A sketch value is the lexicographically first substring of up to 32 bases under a mask, stored as 2 bits per base (the real bases,
not mask ranks). The usual score uses y = length of the shared PREFIX of two sketches, so it stops at the first error. If two reads
share the same locus under a mask, the bases AFTER the first error still agree (substitution) or agree after a shift of one
(insertion or deletion). The tolerant length counts them:

    p       = first mismatch (32 if none)
    run_sub = matching bases after skipping one position in both strings
    run_ins = matching bases when A is shifted one ahead of B (one extra base in A)
    run_del = matching bases when B is shifted one ahead of A
    y_tol   = p + max(run_sub, run_ins, run_del)   if that maximum is >= min_run, else p

The edited base itself is not counted. For unrelated pairs the maximum run after a "repair" is short by chance (a few bases),
so min_run (default 4) keeps chance extensions out. The new y matrix goes through the same scorers as the old one.

  python3 evaluation/tolerant_match.py evaluate --cpp-bin ./lexichash --fasta reads.fasta --gt truth.txt --out out_prefix [--seeds 1 2 3] [--alpha 5]
"""
import argparse
import os
import sys
import tempfile

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lh_eval as E  # noqa: E402
import scorer_ablation as A  # noqa: E402

K = 32
KEEP = {("expdecay", "decay=0.1,top_k=100"): "expdecay_0.1_top100", ("maxy", ""): "maxy", ("expdecay", "decay=0.02,top_k=all"): "expdecay_0.02_all",
        ("count_ge", "t=14"): "count_y14"}


def decode_sketches(S):
    """uint64 sketch matrix (n, H) -> uint8 bases (n, H, 32), first base first."""
    shifts = (2 * (K - 1 - np.arange(K))).astype(np.uint64)
    return ((S[:, :, None] >> shifts[None, None, :]) & np.uint64(3)).astype(np.uint8)


def _first_false(eq, start):
    """For each leading index, the number of consecutive True values in eq (..., 32) beginning at index `start` (same leading shape)."""
    idx = np.arange(K)
    bad = (~eq) & (idx >= start[..., None])
    first_bad = np.where(bad.any(axis=-1), bad.argmax(axis=-1), K)
    return np.clip(first_bad - start, 0, None)


def tolerant_y(a, b, min_run=4):
    """a, b: uint8 (m, H, 32) decoded sketches -> y_tol uint8 (m, H). min_run = 0 means no minimum."""
    eq = a == b
    p = np.where((~eq).any(axis=-1), (~eq).argmax(axis=-1), K)
    eq_sub = eq
    # shifted comparisons: ins: A[k+1] == B[k]; del: A[k] == B[k+1]; the last position has nothing to compare with -> False
    eq_ins = np.zeros_like(eq)
    eq_ins[..., :-1] = a[..., 1:] == b[..., :-1]
    eq_del = np.zeros_like(eq)
    eq_del[..., :-1] = a[..., :-1] == b[..., 1:]
    run_sub = _first_false(eq_sub, p + 1)
    run_ins = _first_false(eq_ins, p)
    run_del = _first_false(eq_del, p)
    best = np.maximum(run_sub, np.maximum(run_ins, run_del))
    best = np.where(p >= K, 0, best)
    use = best >= max(1, min_run)
    return np.minimum(p + np.where(use, best, 0), K).astype(np.uint8)


def _exact(da, db):
    eq = da == db
    return np.where((~eq).any(axis=-1), (~eq).argmax(axis=-1), K).astype(np.uint8)


VARIANTS = [("exact", None), ("tol_min0", 0), ("tol_min4", 4), ("tol_min8", 8)]


def evaluate_pool(D, pairs_a, pairs_b, n, y_true, gt_top, pool, seed, rows, chunk=4000):
    ys = {name: [] for name, _ in VARIANTS}
    scores = {name: {} for name, _ in VARIANTS}
    for s in range(0, len(pairs_a), chunk):
        a, b = pairs_a[s:s + chunk], pairs_b[s:s + chunk]
        da, db = D[a], D[b]
        for name, mr in VARIANTS:
            y = _exact(da, db) if mr is None else tolerant_y(da, db, mr)
            sc = A.apply_scorers(y, y.shape[1])
            for key, short in KEEP.items():
                scores[name].setdefault(short, []).append(sc[key].astype(np.float32))
    for name, _ in VARIANTS:
        for short, parts in scores[name].items():
            v = np.concatenate(parts)
            full = A.to_full_array(v, pairs_a, pairs_b, n) if not pool.startswith("all") else v.astype(np.float64)
            m = A.evaluate_scores(full, y_true, gt_top)
            rows.append(dict(seed=seed, pool=pool, y_variant=name, scorer=short, auprc=m["auprc"], auroc=m["auroc"], p_at_r80=m["p_at_r80"],
                             r_at_p90=m["r_at_p90"], recall_scored=m["recall_scored"]))


def cmd_evaluate(a):
    binary = os.path.abspath(a.cpp_bin)
    lens = E.read_lengths(a.fasta)
    n = len(lens)
    y_true = E.true_pair_labels(E.load_true_pairs(a.gt, lens, E.THETA), n)
    gt_top = A.load_gt_top_idx(a.gt, n, 1000)
    rows = []
    with tempfile.TemporaryDirectory() as wd:
        for seed in a.seeds:
            mask_file = os.path.join(wd, "masks_%d.txt" % seed)
            out = A.run_cpp(binary, a.fasta, wd, a.n_hash, seed, a.alpha, mask_file, "s%d" % seed, rc=False)
            S = A.read_sketches(os.path.join(out, "sketches.txt"))
            D = decode_sketches(S)
            cands = A.read_pairs(os.path.join(out, "pairwise_results.txt"))
            ca = np.array([c[0] for c in cands])
            cb = np.array([c[1] for c in cands])
            evaluate_pool(D, ca, cb, n, y_true, gt_top, "pipeline_a%g" % a.alpha, seed, rows)
            if not a.no_all_pairs:
                iu, ju = np.triu_indices(n, k=1)
                evaluate_pool(D, iu, ju, n, y_true, gt_top, "all_pairs", seed, rows, chunk=2000)
            pd.DataFrame(rows).to_csv(a.out + ".csv", index=False)
            print("seed %d done" % seed, flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(a.out + ".csv", index=False)
    agg = df.groupby(["pool", "scorer", "y_variant"])[["auprc", "p_at_r80", "r_at_p90", "recall_scored"]].mean().reset_index()
    agg.to_csv(a.out + "_summary.csv", index=False)
    print(agg[agg.scorer == "expdecay_0.1_top100"].round(4).to_string(index=False))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    e = sub.add_parser("evaluate")
    e.add_argument("--cpp-bin", required=True)
    e.add_argument("--fasta", required=True)
    e.add_argument("--gt", required=True)
    e.add_argument("--out", required=True)
    e.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    e.add_argument("--alpha", type=float, default=5)
    e.add_argument("--n-hash", type=int, default=500)
    e.add_argument("--no-all-pairs", action="store_true")
    a = ap.parse_args()
    cmd_evaluate(a)


if __name__ == "__main__":
    main()
