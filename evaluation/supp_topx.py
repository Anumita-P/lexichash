#!/usr/bin/env python3
"""Batch 41: the original authors' own top-x averaging rule, scored on the 41 NCTC data sets beside ours.

The LexicHash supplement (Section B, "Details of the comparison to strobemers") scores a pair by the average of its x largest
match lengths, x = 2, 3, 4, 8 for 100, 200, 500, 1,000 masks, to damp spurious matches from short repeats. Our scores
(exponential decay over the top 100, mean of the top 100) extend that idea, so the paper must compare against it. This script
scores the same runs as the baseline table:

  C++ LexicHash, mask seeds 1, 2, 3, no reverse complements, 100 and 500 masks, alpha 5;
  pools all_pairs (every pair) and pipeline_a5 (the 5n pairs the prefix tree returns), truth theta >= 0.2;
  scorers: max-y, mean of the top 2, 3, 4, 8 (the authors' rule is top 2 at 100 masks and top 4 at 500),
           mean of the top 100, exp-decay (0.1, top 100).

The scorer code is evaluation/scorer_ablation.py, unchanged; only its lists of scorers are narrowed here. The C++ binary may be
any build whose sketches are byte-identical to the reference (e.g. --sketch_impl sa on branch sketch-speed, through a wrapper);
the per-set values of max-y, mean of top 100 and exp-decay are checked against the earlier runs by supp_topx_summary.py.

  python3 evaluation/supp_topx.py --cpp-bin lexichash --sjs-repo sjs --out-dir results/supp_topx [--datasets NCTC1080 ...]
Writes <out-dir>/<set>.csv (one row per seed, masks, pool, scorer); a set with an existing CSV is skipped.
"""
import argparse
import os
import sys
import tempfile
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lh_eval as E  # noqa: E402
import scorer_ablation as A  # noqa: E402
from multi_dataset_eval import convert_gt, list_datasets  # noqa: E402

# narrow the scorer grid of scorer_ablation.apply_scorers to what this comparison needs (definitions unchanged)
A.DECAYS = [0.1]
A.TOP_KS = [100]
A.MEAN_KS = [2, 3, 4, 8, 100]
A.COUNT_TS = []
KEEP = {("maxy", ""), ("expdecay", "decay=0.1,top_k=100"), ("meantop", "top_k=2"), ("meantop", "top_k=3"),
        ("meantop", "top_k=4"), ("meantop", "top_k=8"), ("meantop", "top_k=100")}


def run_set(name, a, out_csv):
    fasta = os.path.join(a.sjs_repo, "filtered_fasta", name + "_reads.fasta")
    lens = E.read_lengths(fasta)
    n = len(lens)
    rows = []
    with tempfile.TemporaryDirectory() as wd:
        gt = os.path.join(wd, "gt.txt")
        convert_gt(os.path.join(a.sjs_repo, "groundTruths", name + "_daligner_ground_truth.txt"), gt)
        y_true = E.true_pair_labels(E.load_true_pairs(gt, lens, E.THETA), n)
        for H in a.n_hash:
            for seed in a.seeds:
                d = A.run_cpp(a.cpp_bin, fasta, wd, H, seed, 5, os.path.join(wd, "m%d_%d.txt" % (H, seed)), "h%d_s%d" % (H, seed), rc=False)
                S = A.read_sketches(os.path.join(d, "sketches.txt"))
                assert S.shape == (n, H), S.shape
                cands = A.read_pairs(os.path.join(d, "pairwise_results.txt"))
                sc, ca, cb = A.score_candidates(S, n, cands, "no_rc", H)
                for key, arr in sc.items():
                    if key in KEEP:
                        m = E.evaluate_arrays(A.to_full_array(arr, ca, cb, n), y_true)
                        rows.append(dict(dataset=name, masks=H, seed=seed, pool="pipeline_a5", scorer=key[0], params=key[1],
                                         auprc=m["auprc"], auroc=m["auroc"]))
                sc, _, _ = A.score_all_pairs(S, n, "no_rc", H)
                for key, arr in sc.items():
                    if key in KEEP:
                        m = E.evaluate_arrays(arr.astype(np.float64), y_true)
                        rows.append(dict(dataset=name, masks=H, seed=seed, pool="all_pairs", scorer=key[0], params=key[1],
                                         auprc=m["auprc"], auroc=m["auroc"]))
    pd.DataFrame(rows).to_csv(out_csv + ".part", index=False)
    os.replace(out_csv + ".part", out_csv)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cpp-bin", required=True)
    ap.add_argument("--sjs-repo", required=True, help="clone of TavorB/spectral_jaccard_similarity (filtered_fasta, groundTruths)")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--n-hash", type=int, nargs="+", default=[100, 500])
    ap.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    ap.add_argument("--datasets", nargs="*", default=None)
    a = ap.parse_args()
    a.cpp_bin = os.path.abspath(a.cpp_bin)
    os.makedirs(a.out_dir, exist_ok=True)
    for name in a.datasets or list_datasets(a.sjs_repo):
        out = os.path.join(a.out_dir, name + ".csv")
        if os.path.exists(out):
            print("%s: done, skipped" % name, flush=True)
            continue
        t0 = time.time()
        run_set(name, a, out)
        print("%s: %.0f s" % (name, time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
