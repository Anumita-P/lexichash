#!/usr/bin/env python3
"""Byte-identical check of sketch implementations against --sketch_impl ref on real data sets (batch 38).

For each FASTA and each reverse-complement setting, runs the reference once and every other implementation once with the same
mask file (500 masks, seed 1, min_k 14, max_k 32, alpha 5, 1 thread) and records whether sketches.txt and pairwise_results.txt are
byte-identical, plus the program's own "Sketching took" time (indicative only: runs may share the CPU). Resumable: a (set, rc)
already in the output CSV is skipped.

  python3 tests/check_impl_identical.py --cpp-bin ./lexichash --out results.csv --impl bitmap sa --fasta a.fasta b.fasta ...
"""
import argparse
import csv
import filecmp
import os
import re
import subprocess
import tempfile


def run(binary, fasta, out, impl, mask_file, rc, n_hash):
    os.makedirs(out, exist_ok=True)
    cmd = [binary, "--out", out, "--fasta", fasta, "--n_hash", str(n_hash), "--alpha", "5", "--n_cpu", "1", "--max_k", "32",
           "--min_k", "14", "--seed", "1", "--mask_file", mask_file, "--sketch_impl", impl]
    if not rc:
        cmd.append("--no_rc")
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise SystemExit("run failed: %s %s rc=%s\n%s" % (fasta, impl, rc, (r.stdout + r.stderr)[-500:]))
    m = re.search(r"Sketching took:\s*(\d+)\s*ms", r.stdout + r.stderr)
    return int(m.group(1)) if m else -1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cpp-bin", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--impl", nargs="+", default=["bitmap", "sa"])
    ap.add_argument("--rc", nargs="+", default=["no", "yes"])
    ap.add_argument("--n-hash", type=int, default=500)
    ap.add_argument("--fasta", nargs="+", required=True)
    a = ap.parse_args()
    done = set()
    if os.path.exists(a.out):
        with open(a.out) as fh:
            for row in csv.DictReader(fh):
                done.add((row["set"], row["rc"]))
    new = not os.path.exists(a.out)
    with open(a.out, "a", newline="") as fh:
        w = csv.writer(fh)
        if new:
            w.writerow(["set", "rc", "impl", "sketches_identical", "pairs_identical", "sketch_ms", "ref_sketch_ms"])
        for f in a.fasta:
            name = os.path.basename(f).split("_")[0].split(".")[0]
            for rc in a.rc:
                if (name, rc) in done:
                    continue
                with tempfile.TemporaryDirectory() as tmp:
                    mf = os.path.join(tmp, "masks.txt")
                    ref = os.path.join(tmp, "ref")
                    t_ref = run(a.cpp_bin, f, ref, "ref", mf, rc == "yes", a.n_hash)  # writes the mask file
                    rows = []
                    for impl in a.impl:
                        o = os.path.join(tmp, impl)
                        t = run(a.cpp_bin, f, o, impl, mf, rc == "yes", a.n_hash)
                        rows.append([name, rc, impl,
                                     filecmp.cmp(os.path.join(ref, "sketches.txt"), os.path.join(o, "sketches.txt"), shallow=False),
                                     filecmp.cmp(os.path.join(ref, "pairwise_results.txt"), os.path.join(o, "pairwise_results.txt"),
                                                 shallow=False), t, t_ref])
                    w.writerows(rows)
                    fh.flush()
                    print(name, rc, [(r[2], r[3], r[4], r[5]) for r in rows], "ref", t_ref, flush=True)


if __name__ == "__main__":
    main()
