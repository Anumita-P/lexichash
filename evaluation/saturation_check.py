#!/usr/bin/env python3
"""Saturation check: how often do pairs reach the sketch length (y = 32), by overlap class?

For each read set: one C++ run (500 cyclic masks, numpy RandomState(1), no rc; use the forward-strand copy of a set so that no rc is
needed). Pairs are split into true (overlap fraction theta >= 0.2), weak overlap (0 < theta < 0.2, counted false in the evaluation)
and no overlap (not in the truth file). Per class: share of pairs whose max y is 32, mean number of masks with y = 32, and mean of
the 100 largest y. Pairs without overlap are a random sample of 20,000.

Usage: python3 evaluation/saturation_check.py --cpp-bin BIN --set NAME FASTA TRUTH [--set ...]
"""
import argparse
import os
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lh_eval as E  # noqa: E402
import scorer_ablation as SA  # noqa: E402

H, K = 500, 32


def overlaps(gt, lens):
    best = {}
    with open(gt) as fh:
        for line in fh:
            p = line.split()
            if len(p) < 3:
                continue
            i, j, a = int(p[0]), int(p[1]), float(p[2])
            if i == j:
                continue
            key = (min(i, j), max(i, j))
            best[key] = max(best.get(key, 0.0), a)
    return {k: a / (lens[k[0]] + lens[k[1]] - a) for k, a in best.items() if lens[k[0]] + lens[k[1]] - a > 0}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cpp-bin", required=True)
    ap.add_argument("--set", nargs=3, action="append", metavar=("NAME", "FASTA", "TRUTH"), required=True)
    a = ap.parse_args()
    print("| Set | Class | Pairs | Max y = 32 | Masks with y = 32 | Mean of top 100 y |")
    print("|---|---|---|---|---|---|")
    for name, fasta, gt in a.set:
        lens = E.read_lengths(fasta)
        n = len(lens)
        th = overlaps(gt, lens)
        with tempfile.TemporaryDirectory() as wd:
            mf = os.path.join(wd, "m.txt")
            np.savetxt(mf, np.random.RandomState(1).randint(4, size=(H, K)), fmt="%d", delimiter="")
            o = SA.run_cpp(os.path.abspath(a.cpp_bin), fasta, wd, H, 1, 5, mf, "r", rc=False)
            S = SA.read_sketches(os.path.join(o, "sketches.txt"))
        rng = np.random.RandomState(0)
        cand = set()
        while len(cand) < 20000:
            i, j = sorted(rng.randint(n, size=2))
            if i != j and (i, j) not in th:
                cand.add((i, j))
        classes = {"true (theta >= 0.2)": [k for k, t in th.items() if t >= E.THETA],
                   "weak overlap (0 < theta < 0.2)": [k for k, t in th.items() if t < E.THETA],
                   "no overlap (sample)": sorted(cand)}
        for cname, pairs in classes.items():
            if not pairs:
                continue
            p = np.array(pairs)
            y = SA.prefix_len(S[p[:, 0]] ^ S[p[:, 1]])
            top = -np.sort(-y.astype(np.float32), axis=1)[:, :100]
            print("| %s | %s | %d | %.3f | %.1f | %.2f |" % (name, cname, len(p), (y.max(axis=1) == K).mean(), (y == K).sum(axis=1).mean(),
                                                         top.mean()), flush=True)


if __name__ == "__main__":
    main()
