#!/usr/bin/env python3
"""Mash baseline: the official Mash binary (github.com/marbl/Mash, release v2.3, unmodified), all read pairs.

For each data set and each (k, sketch size, strand mode):
  mash sketch -i -k K -s S [-n] -p T -o <tmp>/reads reads.fasta     (-i: one sketch per read; -n: keep strand)
  mash dist -p T <tmp>/reads.msh <tmp>/reads.msh
The pair score is Mash's own Jaccard estimate, shared hashes / sketch size (column 5 of `mash dist`); pairs sharing no hash
score 0. This script only runs Mash and reads its output; it does not hash or compare anything itself.
Metrics: all C(n, 2) pairs, theta >= 0.2 (evaluation/lh_eval.py), plus pool top_5n (the 5n best pairs). Strand mode `fwd`
(-n, strand kept) matches the NCTC DALIGNER truth, which lists same-strand overlaps only; `canonical` is Mash's default.
Run time and peak memory are those of the two Mash processes (sum of times, larger memory).

  python3 evaluation/baseline_mash.py --mash mash --fasta reads.fasta --gt gt.txt --name NCTC1080 \
      [--ks 12 14 16 21] [--sizes 100 500 1000] [--strands fwd canonical] [--threads 1] --out results/baselines/mash_runs/NCTC1080.csv
"""
import argparse
import csv
import os
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lh_eval as E  # noqa: E402
from baseline_minimap2 import timed, read_names, metric_rows  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mash", default="mash")
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--gt", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--ks", nargs="+", type=int, default=[12, 14, 16, 21])
    ap.add_argument("--sizes", nargs="+", type=int, default=[100, 500, 1000])
    ap.add_argument("--strands", nargs="+", default=["fwd", "canonical"], choices=["fwd", "canonical"])
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    names = read_names(a.fasta)
    index = {nm: i for i, nm in enumerate(names)}
    n = len(names)
    y = E.true_pair_labels(E.load_true_pairs(a.gt, E.read_lengths(a.fasta)), n)
    rows = []
    with tempfile.TemporaryDirectory() as wd:
        for k in a.ks:
            for size in a.sizes:
                for strands in a.strands:
                    base = os.path.join(wd, "r")
                    cmd = [a.mash, "sketch", "-i", "-k", str(k), "-s", str(size), "-p", str(a.threads), "-o", base, a.fasta]
                    if strands == "fwd":
                        cmd.insert(2, "-n")
                    w1, c1, m1 = timed(cmd)
                    dist = os.path.join(wd, "d.tsv")
                    w2, c2, m2 = timed([a.mash, "dist", "-p", str(a.threads), base + ".msh", base + ".msh"], dist)
                    sc = {}
                    with open(dist) as fh:
                        for line in fh:
                            p = line.rstrip("\n").split("\t")
                            i, j = index[p[0]], index[p[1]]
                            if i >= j:
                                continue
                            sh, tot = p[4].split("/")
                            v = float(sh) / float(tot)
                            if v > 0:
                                sc[(i, j)] = v
                    for pool, m in metric_rows(sc, y, n):
                        rows.append(dict(dataset=a.name, method="Mash 2.3", k=k, sketch_size=size, strands=strands, score="jaccard",
                                         pool=pool, threads=a.threads, wall_s=round(w1 + w2, 3), cpu_s=round(c1 + c2, 3),
                                         maxrss_mb=round(max(m1, m2), 1), n_reads=n, **m))
                    r = rows[-2]
                    print("%s Mash k=%d s=%d %-9s auprc=%.3f wall=%.2fs" % (a.name, k, size, strands, r["auprc"], r["wall_s"]), flush=True)
                    os.remove(base + ".msh")
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
