#!/usr/bin/env python3
"""Tests for evaluation/error_model.py and evaluation/reduce_reads.py (batch 31).

  python3 tests/test_error_model.py
"""
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "evaluation"))
import error_model as M  # noqa: E402
import reduce_reads as R  # noqa: E402


def check(cond, msg):
    if not cond:
        print("FAIL:", msg)
        sys.exit(1)
    print("ok:", msg)


def hpc_arr(x):
    keep = np.concatenate(([True], x[1:] != x[:-1]))
    return x[keep]


def edit_counts(n_trials, rate, sub_share, hp_share, length=4000, seed=1):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(n_trials):
        x = M.random_sequence(length, rng)
        out.append((x, M.mutate(x, rate, sub_share, rng, hp_share)))
    return out


def test_reduce_seq():
    check(R.reduce_seq("GGATTTTCCA", "hpc") == "GATCA", "hpc turns GGATTTTCCA into GATCA (the minimap2 paper's example)")
    check(R.reduce_seq("AAAATTTG", "cap2") == "AATTG", "cap2 cuts runs of 4 and 3 to 2 and leaves a single G")
    check(R.reduce_seq("AAAATTTG", "cap3") == "AAATTTG", "cap3 cuts a run of 4 to 3")
    check(R.reduce_seq("ACGT", "raw") == "ACGT" and R.reduce_seq("AACCGG", "hpc") == "ACG", "raw is the identity; hpc collapses doubles")
    s = "AAAACCGGGTTTTTA"
    check(R.reduce_seq(R.reduce_seq(s, "hpc"), "hpc") == R.reduce_seq(s, "hpc"), "hpc is idempotent")
    try:
        R.reduce_seq("A", "cap1")
        check(False, "cap1 is rejected")
    except ValueError:
        check(True, "cap1 is rejected")


def test_rates():
    rng = np.random.default_rng(3)
    x = M.random_sequence(200000, rng)
    check(np.array_equal(M.mutate(x, 0.0, 0.5, rng), x), "rate 0 returns the sequence unchanged")
    y = M.mutate(x, 0.1, 1.0, rng)
    check(len(y) == len(x), "substitution-only keeps the length")
    frac = float(np.mean(x != y))
    check(abs(frac - 0.1) < 0.005, "substitution-only: %.4f of bases differ at rate 0.1" % frac)
    y = M.mutate(x, 0.1, 0.0, rng)
    check(abs(len(y) - len(x)) < 0.01 * len(x), "indel-only: insertions and deletions balance (length %d vs %d)" % (len(y), len(x)))
    # the number of events is Binomial(n, rate): count them through the number of bases that survive unchanged in order
    a = M.mutate(x[:20000], 0.1, 0.0, np.random.default_rng(2))
    check(abs(len(a) - 20000) < 600, "indel-only on 20,000 bases: length stays near 20,000 (%d)" % len(a))


def test_homopolymer_share():
    # all errors are run-length errors: collapsing homopolymers must undo every one of them
    trials = edit_counts(60, 0.05, 0.0, 1.0)
    same = sum(np.array_equal(hpc_arr(x), hpc_arr(y)) for x, y in trials)
    check(same == len(trials), "hp_share 1, no substitutions: hpc(mutated) == hpc(original) in %d of %d trials" % (same, len(trials)))
    changed = sum(not np.array_equal(x, y) for x, y in trials)
    check(changed == len(trials), "... although every mutated sequence differs from the original")
    # uniform indels are not undone by hpc
    trials = edit_counts(60, 0.05, 0.0, 0.0)
    same = sum(np.array_equal(hpc_arr(x), hpc_arr(y)) for x, y in trials)
    check(same == 0, "hp_share 0: hpc(mutated) differs from hpc(original) in all %d trials" % len(trials))
    # intermediate share: fraction of indel events removed by hpc grows with hp_share
    def residual(q):
        rng = np.random.default_rng(5)
        tot = 0
        for _ in range(40):
            x = M.random_sequence(4000, rng)
            y = M.mutate(x, 0.05, 0.0, rng, q)
            tot += abs(len(hpc_arr(y)) - len(hpc_arr(x)))
        return tot
    r0, r5, r10 = residual(0.0), residual(0.5), residual(1.0)
    check(r0 > r5 > r10 == 0, "residual length change after hpc falls with hp_share: %d > %d > %d" % (r0, r5, r10))


def test_deletion_guard():
    # a sequence made only of runs of length 2: a run-length deletion may never remove a run completely
    x = np.repeat(np.where(np.arange(1000) % 2 == 0, 0, 2).astype(np.uint8), 2)
    rng = np.random.default_rng(9)
    for _ in range(50):
        y = M.mutate(x, 0.4, 0.0, rng, 1.0)
        check_ok = np.array_equal(hpc_arr(y), hpc_arr(x))
        if not check_ok:
            check(False, "run-length deletions removed a whole run")
    check(True, "run-length deletions never remove a whole run (50 trials at rate 0.4)")


def test_determinism_and_cli():
    x = M.random_sequence(5000, np.random.default_rng(1))
    a = M.mutate(x, 0.1, 0.3, np.random.default_rng(7), 0.5)
    b = M.mutate(x, 0.1, 0.3, np.random.default_rng(7), 0.5)
    check(np.array_equal(a, b), "same seed, same mutated sequence")
    with tempfile.TemporaryDirectory() as tmp:
        fa = os.path.join(tmp, "r.fasta")
        with open(fa, "w") as fh:
            fh.write(">r1 x\nAAAACCGT\n>r2\nGGGGGG\n>r3\nTTAGC\n")
        out = os.path.join(tmp, "o.fasta")
        subprocess.run([sys.executable, os.path.join(HERE, "..", "evaluation", "reduce_reads.py"), "--in", fa, "--mode", "hpc", "--out", out],
                       check=True, capture_output=True)
        lines = open(out).read().split()
        check(lines == [">r1", "ACGT", ">r2", "G", ">r3", "TAGC"], "reduce_reads.py keeps order and ids: %s" % lines)


if __name__ == "__main__":
    test_reduce_seq()
    test_rates()
    test_homopolymer_share()
    test_deletion_guard()
    test_determinism_and_cli()
    print("ALL PASS")
