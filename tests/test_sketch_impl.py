#!/usr/bin/env python3
"""End-to-end check of --sketch_impl fast against --sketch_impl ref: sketches.txt and pairwise_results.txt must be byte-identical.

  python3 tests/test_sketch_impl.py --cpp-bin ./lexichash [--fasta real_reads.fasta ...]

Synthetic reads (random, homopolymers, tandem repeats, reads that start or end with the preferred string of a mask in the mask file,
short reads) are run for min_k 8, 14, 20, with and without reverse complements, with cyclic and permutation mask files, and with
masks drawn by --seed. Extra FASTA files (for example an NCTC set) are run with the default settings.
"""
import argparse
import os
import random
import subprocess
import sys
import tempfile


def check(cond, msg):
    if not cond:
        print("FAIL:", msg)
        sys.exit(1)
    print("ok:", msg)


def run(binary, fasta, out, impl, min_k, rc, mask_file=None, seed=1, n_hash=40, max_k=32, cpus=1):
    os.makedirs(out, exist_ok=True)
    cmd = [binary, "--out", out, "--fasta", fasta, "--n_hash", str(n_hash), "--alpha", "5", "--n_cpu", str(cpus), "--max_k", str(max_k),
           "--min_k", str(min_k), "--seed", str(seed), "--sketch_impl", impl]
    if mask_file:
        cmd += ["--mask_file", mask_file]
    if not rc:
        cmd.append("--no_rc")
    r = subprocess.run(cmd, capture_output=True, text=True)
    check(r.returncode == 0, "run %s min_k=%d rc=%s: exit 0 %s" % (impl, min_k, rc, r.stderr[-200:]))


def same(a, b, name):
    return open(os.path.join(a, name), "rb").read() == open(os.path.join(b, name), "rb").read()


def make_masks(path, n, max_k, perm, rng):
    masks = []
    with open(path, "w") as fh:
        for _ in range(n):
            if perm:
                digs = []
                pref = []
                for _ in range(max_k):
                    order = rng.sample([0, 1, 2, 3], 4)
                    digs += order
                    pref.append(order[0])
                fh.write("".join(map(str, digs)) + "\n")
            else:
                pref = [rng.randrange(4) for _ in range(max_k)]
                fh.write("".join(map(str, pref)) + "\n")
            masks.append(pref)
    return masks


def make_reads(path, masks, rng, n=70):
    """Preferred base b of a mask entry: cyclic mask digit m means base m, with 0=A 1=T 2=G 3=C as in the C++ code."""
    letters = "ATGC"
    reads = []
    for i in range(n):
        L = rng.choice([32, 33, 40, 47, 60, 120, 300, 700])
        s = [rng.randrange(4) for _ in range(L)]
        kind = i % 8
        pm = rng.choice(masks)
        if kind == 1:
            s = [rng.randrange(4)] * L
        elif kind == 2:
            per = rng.randrange(1, 7)
            for j in range(per, L):
                s[j] = s[j - per]
        elif kind == 3:
            r = rng.randrange(1, 33)
            for j in range(min(r, L)):
                s[j] = pm[j]
        elif kind in (4, 5):
            r = min(L, rng.randrange(15, 32) if kind == 5 else rng.randrange(1, 33))
            for j in range(r):
                s[L - r + j] = pm[j]
        elif kind == 6:
            for _ in range(4):
                r, pos = rng.randrange(1, 33), rng.randrange(L)
                for j in range(r):
                    if pos + j < L:
                        s[pos + j] = pm[j]
        elif kind == 7:
            s = [pm[j % 32] for j in range(L)]
        reads.append("".join(letters[x] for x in s))
    with open(path, "w") as fh:
        for i, r in enumerate(reads):
            fh.write(">r%d\n%s\n" % (i, r))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cpp-bin", required=True)
    ap.add_argument("--fasta", nargs="*", default=[])
    a = ap.parse_args()
    binary = os.path.abspath(a.cpp_bin)
    rng = random.Random(7)
    with tempfile.TemporaryDirectory() as tmp:
        for perm in (False, True):
            mf = os.path.join(tmp, "masks_%d.txt" % perm)
            masks = make_masks(mf, 40, 32, perm, rng)
            fa = os.path.join(tmp, "reads_%d.fasta" % perm)
            make_reads(fa, masks, rng)
            for min_k in (8, 14, 20):
                for rc in (False, True):
                    o1, o2 = os.path.join(tmp, "ref"), os.path.join(tmp, "fast")
                    run(binary, fa, o1, "ref", min_k, rc, mf)
                    run(binary, fa, o2, "fast", min_k, rc, mf)
                    check(same(o1, o2, "sketches.txt"), "perm=%s min_k=%d rc=%s: sketches.txt byte-identical" % (perm, min_k, rc))
                    check(same(o1, o2, "pairwise_results.txt"), "perm=%s min_k=%d rc=%s: pairwise_results.txt byte-identical" % (perm, min_k, rc))
        # masks drawn by --seed, several seeds, 2 threads for the fast version (reads are processed in parallel)
        fa = os.path.join(tmp, "reads_0.fasta")
        for seed in (1, 2, 3):
            o1, o2 = os.path.join(tmp, "ref"), os.path.join(tmp, "fast")
            run(binary, fa, o1, "ref", 14, True, None, seed=seed, n_hash=60)
            run(binary, fa, o2, "fast", 14, True, None, seed=seed, n_hash=60, cpus=2)
            check(same(o1, o2, "sketches.txt"), "seed %d, drawn masks, 2 threads: sketches.txt byte-identical" % seed)
        # smaller max_k
        o1, o2 = os.path.join(tmp, "ref"), os.path.join(tmp, "fast")
        run(binary, fa, o1, "ref", 8, True, None, max_k=20, n_hash=30)
        run(binary, fa, o2, "fast", 8, True, None, max_k=20, n_hash=30)
        check(same(o1, o2, "sketches.txt"), "max_k 20: sketches.txt byte-identical")
        for f in a.fasta:
            o1, o2 = os.path.join(tmp, "ref"), os.path.join(tmp, "fast")
            run(binary, f, o1, "ref", 14, True, None, n_hash=100)
            run(binary, f, o2, "fast", 14, True, None, n_hash=100)
            check(same(o1, o2, "sketches.txt") and same(o1, o2, "pairwise_results.txt"), "%s: sketches.txt and pairwise_results.txt byte-identical" % os.path.basename(f))
    print("ALL PASS")


if __name__ == "__main__":
    main()
