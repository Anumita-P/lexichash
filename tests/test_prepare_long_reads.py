#!/usr/bin/env python3
"""Test for evaluation/prepare_long_reads.py on synthetic noisy reads with known positions (needs mappy; pysam for the BAM check).

Reads are cut from a random 120 kb genome with ONT-like errors (3% substitutions, 2% insertions, 3% deletions) on random strands; the true
position is in the read name. The script maps them back; its truth file must agree with the truth computed from the known positions.

  python3 tests/test_prepare_long_reads.py
"""
import json
import os
import random
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "evaluation"))
import lh_eval as E  # noqa: E402
import simulate_reads as S  # noqa: E402

SCRIPT = os.path.join(HERE, "..", "evaluation", "prepare_long_reads.py")
B = np.frombuffer(b"ACGT", dtype=np.uint8)


def check(cond, msg):
    if not cond:
        print("FAIL:", msg)
        sys.exit(1)
    print("ok:", msg)


def noisy(seq, rng, sub=0.03, ins=0.02, dele=0.03):
    a = np.frombuffer(seq.encode(), dtype=np.uint8).copy()
    a = np.where(rng.random(a.size) < sub, B[rng.integers(0, 4, a.size)], a)
    keep = rng.random(a.size) >= dele
    out = []
    ins_after = rng.random(a.size) < ins
    ib = B[rng.integers(0, 4, a.size)]
    for k in range(a.size):
        if keep[k]:
            out.append(a[k])
        if ins_after[k]:
            out.append(ib[k])
    return bytes(out).decode()


def make(tmp, n_reads=1500, glen=120000):
    rng = np.random.default_rng(7)
    genome = "".join(chr(c) for c in B[rng.integers(0, 4, glen)])
    ref = os.path.join(tmp, "ref.fa")
    with open(ref, "w") as fh:
        fh.write(">chr1\n%s\n" % genome)
    reads = []
    for k in range(n_reads):
        L = int(rng.integers(3000, 7000))
        s = int(rng.integers(0, glen - L))
        strand = "+" if rng.random() < 0.5 else "-"
        sub = genome[s:s + L]
        seq = noisy(sub, rng)
        if strand == "-":
            seq = S.revcomp(seq)
        reads.append(("r%d_%d_%d_%s" % (k, s, s + L, strand), seq))
    fa = os.path.join(tmp, "reads.fasta")
    with open(fa, "w") as fh:
        for n, s in reads:
            fh.write(">%s\n%s\n" % (n, s))
    return ref, fa, reads


def run(args):
    r = subprocess.run([sys.executable, SCRIPT] + args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if r.returncode != 0:
        print(r.stdout)
        sys.exit("script failed")
    return r.stdout


def truth_from_names(names, theta=0.2):
    """True pairs (i < j) at theta from the positions in the read names, the strand column from the names."""
    iv = []
    for n in names:
        _, s, e, st = n.split("_")
        iv.append((int(s), int(e), st))
    out = {}
    for i in range(len(iv)):
        for j in range(i + 1, len(iv)):
            o = min(iv[i][1], iv[j][1]) - max(iv[i][0], iv[j][0])
            if o > 0:
                th = o / ((iv[i][1] - iv[i][0]) + (iv[j][1] - iv[j][0]) - o)
                if th >= theta:
                    out[(i, j)] = iv[i][2] == iv[j][2]
    return out


def test_fasta(tmp, ref, fa):
    out = os.path.join(tmp, "out")
    txt = run(["--reads", fa, "--ref", ref, "--read-type", "ont", "--out-prefix", os.path.join(out, "syn"),
               "--n-windows", "2", "--n-reads", "100", "--depth", "10", "--threads", "2", "--seed", "3"])
    for w in (1, 2):
        name = "syn_w%d" % w
        s = json.load(open(os.path.join(out, name + "_summary.json")))
        check(60 <= s["n_reads"] <= 150, "%s has %d reads (target 100)" % (name, s["n_reads"]))
        names = [l[1:].strip() for l in open(os.path.join(out, name + "_reads.fasta")) if l.startswith(">")]
        seqs = [l.strip() for l in open(os.path.join(out, name + "_reads.fasta")) if not l.startswith(">")]
        got = E.load_true_pairs(os.path.join(out, name + ".txt"), [len(x) for x in seqs])
        want = truth_from_names(names)
        inter = len(got & set(want))
        jac = inter / max(1, len(got | set(want)))
        check(len(want) > 100 and jac >= 0.97, "%s: %d true pairs from positions, %d from mapping, Jaccard %.3f"
              % (name, len(want), len(got), jac))
        # strand column: '-' exactly for opposite-strand pairs
        opp_file = set()
        for l in open(os.path.join(out, name + ".txt")):
            i, j, a, st = l.split()
            if st == "-":
                opp_file.add((min(int(i), int(j)), max(int(i), int(j))))
        opp_true = {p for p, same in want.items() if not same}
        both = got & set(want)
        check(all(((p in opp_file) == (p in opp_true)) for p in both), "%s: strand column agrees on the shared pairs" % name)
        # fwd control: '-' reads are reverse-complemented back, so every read matches the genome strand
        fseqs = [l.strip() for l in open(os.path.join(out, name + "_fwd_reads.fasta")) if not l.startswith(">")]
        check(all((fs == S.revcomp(s)) if n.endswith("_-") else (fs == s) for n, s, fs in zip(names, seqs, fseqs)),
              "%s: _fwd file flips exactly the '-' reads" % name)
        check(all(l.split()[3] == "+" for l in open(os.path.join(out, name + "_fwd.txt"))), "%s: fwd truth is all '+'" % name)
    return txt


def test_bam(tmp, ref, reads):
    try:
        import pysam
    except ImportError:
        print("skip: pysam not installed, BAM input not tested")
        return
    bam = os.path.join(tmp, "reads.bam")
    hdr = pysam.AlignmentHeader.from_dict({"HD": {"VN": "1.6"}})
    with pysam.AlignmentFile(bam, "wb", header=hdr) as fh:
        for n, s in reads[:600]:
            r = pysam.AlignedSegment(hdr)
            r.query_name, r.query_sequence, r.flag = n, s, 4
            fh.write(r)
    fa2 = os.path.join(tmp, "first600.fasta")
    with open(fa2, "w") as fh:
        for n, s in reads[:600]:
            fh.write(">%s\n%s\n" % (n, s))
    for tag, rd in (("bam", bam), ("fa", fa2)):
        run(["--reads", rd, "--ref", ref, "--read-type", "ont", "--out-prefix", os.path.join(tmp, "o_" + tag, "x"),
             "--n-windows", "1", "--n-reads", "100", "--depth", "10", "--threads", "1", "--seed", "5"])
    a = open(os.path.join(tmp, "o_bam", "x_w1_reads.fasta")).read()
    b = open(os.path.join(tmp, "o_fa", "x_w1_reads.fasta")).read()
    check(a == b and len(a) > 0, "unaligned BAM input gives the same reads as FASTA input")


def test_heldout(tmp, ref, fa):
    """--exclude-reads drops the reads of earlier sets; --offset moves the windows."""
    base = os.path.join(tmp, "ho_base", "a")
    run(["--reads", fa, "--ref", ref, "--read-type", "ont", "--out-prefix", base, "--n-windows", "2", "--n-reads", "100",
         "--depth", "10", "--threads", "1", "--seed", "3"])
    tsvs = [base + "_w%d_reads.tsv" % w for w in (1, 2)]
    used = set()
    for t in tsvs:
        used.update(l.split("\t", 1)[0] for l in list(open(t))[1:])
    ho = os.path.join(tmp, "ho_new", "b")
    txt = run(["--reads", fa, "--ref", ref, "--read-type", "ont", "--out-prefix", ho, "--n-windows", "2", "--n-reads", "100",
               "--depth", "10", "--threads", "1", "--seed", "3", "--offset", "0.5", "--exclude-reads"] + tsvs)
    check("excluded %d reads" % len(used) in txt, "held-out run reports the %d excluded reads" % len(used))
    new = set()
    for w in (1, 2):
        new.update(l.split("\t", 1)[0] for l in list(open(ho + "_w%d_reads.tsv" % w))[1:])
    check(len(new) > 0 and not (new & used), "held-out sets share no read with the earlier sets (%d new reads)" % len(new))
    s0 = json.load(open(base + "_w1_summary.json"))
    s1 = json.load(open(ho + "_w1_summary.json"))
    check(s1["window_offset"] == 0.5 and s1["excluded_reads"] == len(used) and s1["window_start"] != s0["window_start"],
          "summary records the offset (%.1f), the excluded reads and a moved window (%d -> %d)"
          % (s1["window_offset"], s0["window_start"], s1["window_start"]))


def main():
    try:
        import mappy  # noqa: F401
    except ImportError:
        print("skip: mappy not installed (pip install mappy)")
        return
    with tempfile.TemporaryDirectory() as tmp:
        ref, fa, reads = make(tmp)
        test_fasta(tmp, ref, fa)
        test_bam(tmp, ref, reads)
        test_heldout(tmp, ref, fa)
    print("ALL PASS")


if __name__ == "__main__":
    main()
