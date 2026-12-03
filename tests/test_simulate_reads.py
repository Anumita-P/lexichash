#!/usr/bin/env python3
"""Tests for evaluation/simulate_reads.py: the ground-truth arithmetic on hand-made reads (no PBSIM needed), and, when
PBSIM is available (environment PBSIM and PBSIM_DATA), a real simulation checked against the k-mers of the reads.

  python3 tests/test_simulate_reads.py
  PBSIM=<pbsim executable> PBSIM_DATA=<pbsim3/data> python3 tests/test_simulate_reads.py
"""
import gzip
import os
import random
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "evaluation"))
import simulate_reads as S  # noqa: E402
import lh_eval as E  # noqa: E402


def check(cond, msg):
    if not cond:
        print("FAIL:", msg)
        sys.exit(1)
    print("ok:", msg)


def mk(contig, start, end, strand, length=None):
    return dict(name="r", contig=contig, start=start, end=end, strand=strand, seq="A" * (length or (end - start)))


def test_arithmetic():
    check(S.revcomp("AACGTN") == "NACGTT", "revcomp")
    reads = [mk(1, 0, 1000, "+"), mk(1, 500, 1500, "-"), mk(1, 900, 1900, "+"), mk(2, 0, 1000, "+"), mk(1, 5000, 6000, "+")]
    pairs = S.true_pairs(reads, 0.0)
    got = {(i, j): (o, same) for i, j, o, th, same in pairs}
    check(set(got) == {(0, 1), (0, 2), (1, 2)}, "only overlapping reads on the same contig are paired (%s)" % sorted(got))
    check(got[(0, 1)] == (500, False) and got[(0, 2)] == (100, True) and got[(1, 2)] == (600, False), "overlap and strand of each pair")
    th = {(i, j): t for i, j, o, t, s in pairs}
    check(abs(th[(0, 1)] - 500 / 1500) < 1e-12, "theta_ref = o / (s1 + s2 - o)")
    # reads out of file order: pair indices are file indices with i < j
    shuffled = [reads[2], reads[0], reads[1]]
    p2 = S.true_pairs(shuffled, 0.0)
    check(all(i < j for i, j, *_ in p2) and len(p2) == 3, "pair indices follow file order, i < j")


def test_truth_file_and_loader():
    # reads with 2% extra length (insertions): the loader's theta must stay close to theta_ref
    reads = [mk(1, 0, 1000, "+", 1020), mk(1, 250, 1250, "-", 1020), mk(1, 700, 1700, "+", 1020)]
    pairs = S.true_pairs(reads, 0.0)
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "gt.txt")
        S.write_truth(p, reads, pairs, False)
        lines = [l.split() for l in open(p)]
        check([l[3] for l in lines] == ["-", "+", "-"], "strand column: same strand '+', opposite strand '-' (%s)" % [l[3] for l in lines])
        lens = [len(r["seq"]) for r in reads]
        import numpy as np
        tp = E.load_true_pairs(p, np.array(lens), theta=0.2)
        want = {(i, j) for i, j, o, t, s in pairs if t >= 0.2}
        check(tp == want, "load_true_pairs reproduces the exact theta_ref >= 0.2 pairs (%s vs %s)" % (sorted(tp), sorted(want)))
        S.write_truth(p, reads, pairs, True)
        check(all(l.split()[3] == "+" for l in open(p)), "forward-only truth has '+' on every line")


def test_pbsim():
    pb, data = os.environ.get("PBSIM"), os.environ.get("PBSIM_DATA")
    if not (pb and os.path.exists(pb) and data and os.path.isdir(data)):
        print("skip: real PBSIM run (set PBSIM and PBSIM_DATA)")
        return
    random.seed(11)
    g = "".join(random.choice("ACGT") for _ in range(300000))
    with tempfile.TemporaryDirectory() as d:
        fa = os.path.join(d, "g.fa")
        open(fa, "w").write(">c1\n" + "\n".join(g[i:i + 80] for i in range(0, len(g), 80)) + "\n")
        pre = os.path.join(d, "t")
        subprocess.run([sys.executable, os.path.join(HERE, "..", "evaluation", "simulate_reads.py"), "--genome", fa, "--out-prefix", pre,
                        "--pbsim", pb, "--errhmm", os.path.join(data, "ERRHMM-SEQUEL.model"), "--depth", "6", "--seed", "5"],
                       check=True, stdout=subprocess.DEVNULL)
        rd = lambda p: [l.strip() for l in gzip.open(p, "rt")][1::2]
        mixed, fwd = rd(pre + "_reads.fasta.gz"), rd(pre + "_fwd_reads.fasta.gz")
        tsv = [l.split("\t") for l in open(pre + "_reads.tsv")][1:]
        check(len(mixed) == len(fwd) == len(tsv) > 50, "mixed and forward copies have the same reads (%d)" % len(mixed))
        k = 12
        km = lambda s: {s[i:i + k] for i in range(len(s) - k + 1)}
        bad = 0
        for m, f, r in zip(mixed, fwd, tsv):
            if (S.revcomp(m) if r[4] == "-" else m) != f:
                bad += 1
        check(bad == 0, "forward copy = '-' reads reverse-complemented")
        # every read shares far more 12-mers with its reference span on the labelled strand than on the other one
        wrong = 0
        for m, r in zip(mixed[:80], tsv[:80]):
            seg = g[int(r[2]):int(r[3])]
            a, b = len(km(m) & km(seg)), len(km(m) & km(S.revcomp(seg)))
            if (r[4] == "+" and a < 5 * b) or (r[4] == "-" and b < 5 * a):
                wrong += 1
        check(wrong == 0, "labelled strand matches the read's k-mers (80 reads)")
        frac = sum(r[4] == "-" for r in tsv) / len(tsv)
        check(0.35 < frac < 0.65, "about half of the reads on each strand (%.2f)" % frac)
        t = [l.split() for l in open(pre + "_ground_truth.txt")]
        f_ = [l.split() for l in open(pre + "_fwd_ground_truth.txt")]
        check(len(t) == len(f_) and [x[:3] for x in t] == [x[:3] for x in f_], "same pairs and lengths in both truth files")
        check(any(x[3] == "-" for x in t) and all(x[3] == "+" for x in f_), "strand column: mixed has '-', control has none")


if __name__ == "__main__":
    test_arithmetic()
    test_truth_file_and_loader()
    test_pbsim()
    print("ALL SIMULATE_READS TESTS PASSED")
