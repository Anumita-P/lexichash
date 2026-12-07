#!/usr/bin/env python3
"""Time the LexicHash C++ program on one data set, the same way the baselines are timed (os.wait4 on the process, one thread).

Settings match the original-code runs of evaluation/run_original.py: no reverse complements (--no_rc), alpha 5 (the 5n best
pairs are written), min/max match 14/32, mask seed 1, and each mask count in --n-hash. Several binaries can be timed (for
example the `ref` and `fast` sketching of the sketch-speed branch: --label ref=./lh --label fast=./lh_fast:--sketch_impl,fast).

  python3 evaluation/time_lexichash_cpp.py --fasta reads.fasta --name NCTC1080 --bin ref=./lexichash [--n-hash 100 500] --out t.csv
"""
import argparse
import csv
import os
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from baseline_minimap2 import timed, read_names  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--bin", action="append", required=True, help="LABEL=PATH[:EXTRA,ARGS]")
    ap.add_argument("--n-hash", nargs="+", type=int, default=[100, 500])
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    n = len(read_names(a.fasta))
    rows = []
    for spec in a.bin:
        label, rest = spec.split("=", 1)
        path, _, extra = rest.partition(":")
        for h in a.n_hash:
            with tempfile.TemporaryDirectory() as wd:
                cmd = [path, "--out", wd, "--fasta", a.fasta, "--n_hash", str(h), "--alpha", "5", "--n_cpu", "1", "--max_k", "32",
                       "--min_k", "14", "--seed", "1", "--mask_file", os.path.join(wd, "masks.txt"), "--no_rc"] + ([x for x in extra.split(",") if x])
                wall, cpu, rss = timed(cmd)
            rows.append(dict(dataset=a.name, method="LexicHash C++ (%s)" % label, n_hash=h, threads=1, wall_s=round(wall, 3),
                             cpu_s=round(cpu, 3), maxrss_mb=round(rss, 1), n_reads=n))
            print("%s %s H=%d wall=%.1fs" % (a.name, label, h, wall), flush=True)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
