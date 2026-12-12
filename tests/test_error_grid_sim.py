#!/usr/bin/env python3
"""Test for evaluation/simulate_error_grid.py: the truth file must agree with the reference-coordinate overlaps of the reads.

  python3 tests/test_error_grid_sim.py
"""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "evaluation"))
import lh_eval as E  # noqa: E402

SCRIPT = os.path.join(HERE, "..", "evaluation", "simulate_error_grid.py")


def check(cond, msg):
    if not cond:
        print("FAIL:", msg)
        sys.exit(1)
    print("ok:", msg)


def run(tmp, tag, error, sub, hp, seed=1, n=80, genome=200000):
    prefix = os.path.join(tmp, tag)
    subprocess.run([sys.executable, SCRIPT, "--random-genome", str(genome), "--n-reads", str(n), "--mean-length", "6000",
                    "--error", str(error), "--sub-share", str(sub), "--hp-share", str(hp), "--seed", str(seed), "--out-prefix", prefix],
                   check=True, capture_output=True)
    return prefix


def reference_pairs(prefix, theta=0.2):
    rows = [l.split("\t") for l in open(prefix + "_reads.tsv").read().strip().split("\n")[1:]]
    s = np.array([int(r[1]) for r in rows])
    e = np.array([int(r[2]) for r in rows])
    out = set()
    for i in range(len(rows)):
        for j in range(i + 1, len(rows)):
            o = max(0, min(e[i], e[j]) - max(s[i], s[j]))
            if o / ((e[i] - s[i]) + (e[j] - s[j]) - o) >= theta:
                out.add((i, j))
    return out


def test_exact_without_errors(tmp):
    p = run(tmp, "clean", 0.0, 1.0, 0.0)
    lens = E.read_lengths(p + "_reads.fasta")
    got = E.load_true_pairs(p + "_ground_truth.txt", lens)
    ref = reference_pairs(p)
    check(len(ref) > 50 and got == ref, "no errors: truth equals the brute-force reference-coordinate pairs (%d pairs)" % len(ref))
    summ = json.load(open(p + "_truth_summary.json"))
    check(summ["true_pairs_theta02"] == len(ref), "summary counts the same pairs")


def test_with_errors(tmp):
    p = run(tmp, "noisy", 0.12, 0.2, 0.5)
    lens = E.read_lengths(p + "_reads.fasta")
    got = E.load_true_pairs(p + "_ground_truth.txt", lens)
    ref = reference_pairs(p)
    diff = len(got ^ ref)
    check(diff <= 0.05 * len(ref), "12%% errors: truth differs from the reference pairs in %d of %d pairs (indel-rate effect on theta)" % (diff, len(ref)))
    check(abs(lens.mean() - 6000) < 1500, "mean read length near the requested 6,000 (%.0f)" % lens.mean())


def test_reproducible(tmp):
    a = run(tmp, "r1", 0.1, 0.5, 0.0, seed=4)
    b = run(tmp, "r2", 0.1, 0.5, 0.0, seed=4)
    check(open(a + "_reads.fasta").read() == open(b + "_reads.fasta").read(), "same seeds give identical reads")
    c = run(tmp, "r3", 0.1, 0.5, 0.0, seed=5)
    check(open(a + "_reads.fasta").read() != open(c + "_reads.fasta").read(), "a different seed gives different reads")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        test_exact_without_errors(tmp)
        test_with_errors(tmp)
        test_reproducible(tmp)
    print("ALL PASS")
