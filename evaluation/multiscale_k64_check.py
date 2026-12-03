#!/usr/bin/env python3
"""Equal-budget check of a scale above 32 (the C++ program stops at 32), on one data set, with the Python sketches of multiscale_eval.py.

500 masks in every configuration: single scale 32 (2 x 250 masks), single scale 64 (2 x 250), and the mix 250 @ 64 + 250 @ 32.
The y of a mask is the exact shared prefix length of the two sketches, capped at the K of its scale; scorers as in
multiscale_equal_budget.py (max y; exp-decay 0.1 / top 100 of y/K; mean of the top 100 of y/K). All pairs are scored.

  python3 evaluation/multiscale_k64_check.py --fasta NCTC1080_reads.fasta --gt NCTC1080.txt --out OUT --seeds 1 2
"""
import argparse
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lh_eval as E  # noqa: E402
import mask_strategies as MS  # noqa: E402
import multiscale_eval as ME  # noqa: E402
import scorer_ablation as SA  # noqa: E402

MIN_K = 14


def block(enc, rng, H, K, procs):
    masks = rng.integers(0, 4, size=(H, K)).astype(np.uint8)
    S = ME.sketch_all(enc, masks, K, MIN_K, procs)
    y, iu, ju = ME.y_all_pairs(ME.pack(S), K)
    return y


def score(blocks, w=0.9, top=100):
    """blocks: list of (y uint8 (pairs, h), K). Scores over all pairs in chunks."""
    npairs = blocks[0][0].shape[0]
    out = {k: np.empty(npairs) for k in ("maxy", "expdecay", "mean100")}
    wt = w ** np.arange(top)
    for s in range(0, npairs, 20000):
        z = np.concatenate([yy[s:s + 20000].astype(np.float32) / K for yy, K in blocks], axis=1)
        raw = np.concatenate([yy[s:s + 20000] for yy, K in blocks], axis=1)
        top_z = -np.sort(-z, axis=1)[:, :top]
        out["maxy"][s:s + 20000] = raw.max(axis=1)
        out["expdecay"][s:s + 20000] = top_z @ wt
        out["mean100"][s:s + 20000] = top_z.mean(axis=1)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--gt", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--seeds", type=int, nargs="+", default=[1, 2])
    ap.add_argument("--procs", type=int, default=2)
    ap.add_argument("--long-k", type=int, default=64)
    a = ap.parse_args()
    LK = a.long_k
    enc = [MS.encode(s) for s in MS.read_fasta(a.fasta)]
    lens = E.read_lengths(a.fasta)
    n = len(lens)
    y_true = E.true_pair_labels(E.load_true_pairs(a.gt, lens, E.THETA), n)
    gt_top = SA.load_gt_top_idx(a.gt, n, 1000)
    rows = []
    for seed in a.seeds:
        t0 = time.time()
        rng = np.random.default_rng(seed)
        A_long, B_long = block(enc, rng, 250, LK, a.procs), block(enc, rng, 250, LK, a.procs)
        A_32, B_32 = block(enc, rng, 250, 32, a.procs), block(enc, rng, 250, 32, a.procs)
        cfgs = {"single K=32 (500 masks)": [(A_32, 32), (B_32, 32)],
                "single K=%d (500 masks)" % LK: [(A_long, LK), (B_long, LK)],
                "250@%d+250@32" % LK: [(A_long, LK), (A_32, 32)]}
        for name, blocks in cfgs.items():
            sc = score(blocks)
            for scorer, v in sc.items():
                met = SA.evaluate_scores(v, y_true, gt_top)
                rows.append(dict(seed=seed, config=name, scorer=scorer, **met))
                print("seed %d  %-26s %-9s auprc %.4f" % (seed, name, scorer, met["auprc"]), flush=True)
        # how much information is there above 32? share of true pairs with a mask whose y exceeds 32 at scale LK
        iu, ju = np.triu_indices(n, k=1)
        mx = np.maximum(A_long.max(axis=1), B_long.max(axis=1))
        tp = y_true.astype(bool)
        print("seed %d: true pairs with max y > 32 at scale %d: %.3f; non-true pairs: %.5f; max y over true pairs: median %d"
              % (seed, LK, (mx[tp] > 32).mean(), (mx[~tp] > 32).mean(), np.median(mx[tp])), flush=True)
        rows.append(dict(seed=seed, config="share of true pairs with max y > 32", scorer="info", auprc=float((mx[tp] > 32).mean())))
        pd.DataFrame(rows).to_csv(a.out + ".csv", index=False)
        print("seed %d done in %.0f s" % (seed, time.time() - t0), flush=True)
    df = pd.DataFrame(rows)
    df[df.scorer != "info"].groupby(["config", "scorer"]).auprc.agg(["mean", "std"]).to_csv(a.out + "_summary.csv")


if __name__ == "__main__":
    main()
