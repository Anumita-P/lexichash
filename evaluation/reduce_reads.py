#!/usr/bin/env python3
"""Homopolymer reductions of a read set, keeping read order and ids.

  raw     unchanged (copy)
  hpc     every run of identical bases collapsed to one base (as minimap2 -H, MBG)
  cap2    runs longer than 2 cut to 2 (keeps "short vs long" run information)
  capN    any N >= 2: runs longer than N cut to N

The read ORDER is unchanged, so the ground truth (read indices) stays valid. Read LENGTHS change, and the truth files store an
alignment length that is turned into theta with the read lengths, so evaluate with the ORIGINAL reads' lengths:
    evaluation/scorer_ablation.py --fasta reduced.fasta --truth-fasta original.fasta --gt truth.txt ...

Usage:
  python3 evaluation/reduce_reads.py --in reads.fasta[.gz] --mode hpc --out reads_hpc.fasta[.gz] [--stats stats.tsv]
"""
import argparse
import gzip
import re
import sys

import numpy as np


def reduce_seq(seq, mode):
    if mode == "raw":
        return seq
    if mode == "hpc":
        return re.sub(r"(.)\1+", r"\1", seq)
    m = re.fullmatch(r"cap(\d+)", mode)
    if m and int(m.group(1)) >= 2:
        n = int(m.group(1))
        return re.sub(r"(.)\1{%d,}" % n, lambda g: g.group(1) * n, seq)
    raise ValueError("mode must be raw, hpc or capN (N >= 2), got %r" % mode)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--mode", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stats", help="write a one-line TSV with the mean read length before and after")
    a = ap.parse_args()
    import pyfastx
    op = gzip.open if a.out.endswith(".gz") else open
    before, after = [], []
    with op(a.out, "wt") as fh:
        for rec in pyfastx.Fastx(a.inp):
            name, seq = rec[0], rec[1].upper()
            new = reduce_seq(seq, a.mode)
            before.append(len(seq))
            after.append(len(new))
            fh.write(">%s\n%s\n" % (name, new))
    line = "mode\treads\tmean_len_before\tmean_len_after\tshare_kept\n%s\t%d\t%.1f\t%.1f\t%.4f\n" % (
        a.mode, len(before), np.mean(before), np.mean(after), float(np.sum(after)) / max(float(np.sum(before)), 1.0))
    sys.stderr.write(line)
    if a.stats:
        open(a.stats, "w").write(line)


if __name__ == "__main__":
    main()
