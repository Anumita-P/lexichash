"""Do 24 orders change which substrings are chosen? Compare the substrings chosen by cyclic and 24-order masks on a few NCTC sets (seed 1).
Usage: LH_BIN=... LH_FASTA_DIR=... LH_GT_DIR=... python3 evaluation/mask_permutations_complexity.py NCTC1080 NCTC92 NCTC3046
For every sketch value (32 bases): longest homopolymer run, number of distinct 2-mers, share of each base;
and for true pairs, the mean y split by whether the chosen substring is low-complexity (run >= 6)."""
import itertools
import os
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lh_eval as E  # noqa: E402
import scorer_ablation as SA  # noqa: E402
import mask_permutations as MP  # noqa: E402

BIN, FD, GD = os.environ["LH_BIN"], os.environ["LH_FASTA_DIR"], os.environ["LH_GT_DIR"]  # C++ binary, NAME_reads.fasta folder, truth folder


def decode(S):
    sh = np.arange(31, -1, -1, dtype=np.uint64) * np.uint64(2)
    return ((S[..., None] >> sh) & np.uint64(3)).astype(np.int8)  # (..., 32) bases 0..3


def longest_run(B):
    run = np.ones(B.shape[:-1], dtype=np.int16)
    best = run.copy()
    for j in range(1, B.shape[-1]):
        same = B[..., j] == B[..., j - 1]
        run = np.where(same, run + 1, 1)
        best = np.maximum(best, run)
    return best


def distinct_2mers(B):
    d = B[..., :-1].astype(np.int16) * 4 + B[..., 1:]
    out = np.zeros(B.shape[:-1], dtype=np.int16)
    for v in range(16):
        out += (d == v).any(axis=-1)
    return out


for name in sys.argv[1:]:
    fa = MP.find_fasta(FD, name)
    lens = E.read_lengths(fa)
    n = len(lens)
    y_true = E.true_pair_labels(E.load_true_pairs(os.path.join(GD, name + ".txt"), lens, E.THETA), n)
    iu, ju = np.triu_indices(n, k=1)
    t = np.flatnonzero(y_true)
    for arm in ("cyclic", "perm24"):
        with tempfile.TemporaryDirectory() as wd:
            mf = os.path.join(wd, "m.txt")
            MP.write_masks(mf, arm, 1)
            o = SA.run_cpp(BIN, fa, wd, 500, 1, 5, mf, "r", rc=False)
            S = SA.read_sketches(os.path.join(o, "sketches.txt"))
        B = decode(S)
        lr = longest_run(B)
        d2 = distinct_2mers(B)
        comp = [(B == b).mean() for b in range(4)]
        yt = SA.prefix_len(S[iu[t]] ^ S[ju[t]])
        low = (lr[iu[t]] >= 6) | (lr[ju[t]] >= 6)
        print("%s %-7s run>=6 %.3f  mean run %.2f  distinct 2-mers %.2f  A/T/G/C %s  true-pair mean y: low-complexity %.2f (%.3f of values), other %.2f" % (
            name, arm, (lr >= 6).mean(), lr.mean(), d2.mean(), " ".join("%.3f" % c for c in comp),
            yt[low].mean(), low.mean(), yt[~low].mean()), flush=True)
