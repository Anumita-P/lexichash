"""Tests for permutation masks in the C++ program (mask-permutations experiment).

Default masks use, at each position, one of 4 cyclic base orders (rank of base b = (b - m) mod 4). A mask file with 4 digits per
position gives any of the 24 orders instead. Checks:
A. The 24 orders and their rank tables are valid; the 4 cyclic orders are among them.
B. Old (cyclic, 0-3) mask files give exactly the same sketches and pairs as the baseline binary (--base-bin), with and without rc.
C. C++ sketches equal a brute-force Python reference (every start position, rank tuples compared, ties to the first position),
   for cyclic masks, for the same cyclic orders written in the permutation format, and for random 24-permutation masks.
   Reads include short ones so that end-of-read padding is exercised.
D. In permutation format the padding base is the last-ranked base; cyclic files keep the original value m ^ 3.
   The cyclic orders written as permutations differ from the cyclic file only in sketches that use padding.
E. Malformed files are refused (mixed formats, a position that is not an order of 0-3).

Usage: python3 tests/test_mask_permutations.py --cpp-bin NEW_BINARY --base-bin BINARY_BUILT_FROM_MAIN
"""
import argparse
import itertools
import os
import subprocess
import sys
import tempfile

import numpy as np

MAX_K, MIN_K, N_HASH = 32, 14, 40
PERMS = [tuple(p) for p in itertools.permutations(range(4))]   # same order as std::next_permutation from 0,1,2,3
RANK = np.zeros((24, 4), dtype=np.int64)
for _p, _o in enumerate(PERMS):
    for _r, _b in enumerate(_o):
        RANK[_p, _b] = _r
CYCLIC = [PERMS.index(tuple((m + r) % 4 for r in range(4))) for m in range(4)]
INT_TO_BASE = "ATGC"


def write_cyclic(path, masks):
    with open(path, "w") as fh:
        for m in masks:
            fh.write("".join(str(int(x)) for x in m) + "\n")


def write_perm(path, perm_masks):
    with open(path, "w") as fh:
        for m in perm_masks:
            fh.write("".join("".join(str(b) for b in PERMS[p]) for p in m) + "\n")


def make_reads(rng, n_reads=60):
    genome = rng.randint(4, size=6000)
    reads = []
    for i in range(n_reads):
        L = int(rng.choice([40, 45, 50, 60, 80, 120, 300, 600]))
        s = rng.randint(0, len(genome) - L)
        r = genome[s:s + L].copy()
        flip = rng.rand(L) < 0.03                        # a few substitutions so reads differ
        r[flip] = rng.randint(4, size=int(flip.sum()))
        reads.append(r)
    return reads


def write_fasta(path, reads):
    with open(path, "w") as fh:
        for i, r in enumerate(reads):
            fh.write(">r%d\n%s\n" % (i, "".join(INT_TO_BASE[b] for b in r)))


def run(binary, fasta, mask_file, workdir, name, rc=False):
    out = os.path.join(workdir, name)
    os.makedirs(out, exist_ok=True)
    cmd = [binary, "--out", out, "--fasta", fasta, "--n_hash", str(N_HASH), "--alpha", "0", "--n_cpu", "2",
           "--max_k", str(MAX_K), "--min_k", str(MIN_K), "--mask_file", mask_file]
    if not rc:
        cmd.append("--no_rc")
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError("run %s failed (%d):\n%s\n%s" % (name, res.returncode, res.stdout[-500:], res.stderr[-500:]))
    with open(os.path.join(out, "pairwise_results.txt")) as fh:
        pairs = sorted(l.strip() for l in fh if l.strip())
    with open(os.path.join(out, "sketches.txt")) as fh:
        sk = [np.array(l.split(":", 1)[1].split(), dtype=np.uint64) for l in fh if ":" in l]
    return pairs, np.vstack(sk)


def ref_sketch(seq, rank_rows, pad_bases):
    """Lexicographically first MAX_K-substring (start < len - MIN_K); positions past the read end rank last (4).
    rank_rows: (MAX_K, 4) rank of each base at each position; pad_bases: (MAX_K,) base written past the read end.
    Returns (value, padded?)."""
    n = len(seq)
    starts = np.arange(n - MIN_K)
    padded_seq = np.concatenate([seq, np.full(MAX_K, 4)])
    win = padded_seq[starts[:, None] + np.arange(MAX_K)[None, :]]
    tbl = np.concatenate([rank_rows, np.full((MAX_K, 1), 4)], axis=1)
    keys = tbl[np.arange(MAX_K)[None, :], win]
    i = int(np.lexsort(keys.T[::-1])[0])               # stable: ties keep the smallest start
    val = 0
    for j in range(MAX_K):
        b = int(seq[i + j]) if i + j < n else int(pad_bases[j])
        val = val * 4 + b
    return np.uint64(val), i + MAX_K > n


def ref_sketches(reads, masks, kind):
    """kind 'cyclic': masks hold m in 0..3, pad m ^ 3. kind 'perm': masks hold permutation indices, pad = last-ranked base."""
    S = np.zeros((len(reads), len(masks)), dtype=np.uint64)
    P = np.zeros_like(S, dtype=bool)
    for h, m in enumerate(masks):
        m = np.asarray(m)
        if kind == "cyclic":
            rank_rows = (np.arange(4)[None, :] - m[:, None]) % 4
            pad = m ^ 3
        else:
            rank_rows = RANK[m]
            pad = np.array([PERMS[p][3] for p in m])
        for r, seq in enumerate(reads):
            S[r, h], P[r, h] = ref_sketch(seq, rank_rows, pad)
    return S, P


def check(cond, msg):
    print(("PASS  " if cond else "FAIL  ") + msg)
    if not cond:
        check.failed = True


check.failed = False


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cpp-bin", required=True)
    ap.add_argument("--base-bin", required=True, help="binary built from main (before this change)")
    a = ap.parse_args()
    new, base = os.path.abspath(a.cpp_bin), os.path.abspath(a.base_bin)
    rng = np.random.RandomState(7)

    # A. tables
    check(len(set(PERMS)) == 24 and all(sorted(RANK[p]) == [0, 1, 2, 3] for p in range(24)), "24 distinct orders, each rank row is 0..3")
    check(all(RANK[p, PERMS[p][r]] == r for p in range(24) for r in range(4)), "rank of the r-th preferred base is r")
    check(all(list((np.arange(4) - m) % 4) == list(RANK[CYCLIC[m]]) for m in range(4)), "the 4 cyclic orders are among the 24")

    reads = make_reads(rng)
    cyc = rng.randint(4, size=(N_HASH, MAX_K))
    cyc_as_perm = np.array([[CYCLIC[m] for m in row] for row in cyc])
    rand_perm = rng.randint(24, size=(N_HASH, MAX_K))

    with tempfile.TemporaryDirectory() as wd:
        fa = os.path.join(wd, "r.fasta")
        write_fasta(fa, reads)
        f_cyc, f_cp, f_rp = (os.path.join(wd, x) for x in ("cyc.txt", "cyc_perm.txt", "rand_perm.txt"))
        write_cyclic(f_cyc, cyc)
        write_perm(f_cp, cyc_as_perm)
        write_perm(f_rp, rand_perm)

        # B. old format unchanged
        for rc in (False, True):
            pb, sb = run(base, fa, f_cyc, wd, "base_rc%d" % rc, rc)
            pn, sn = run(new, fa, f_cyc, wd, "new_rc%d" % rc, rc)
            check(pb == pn and np.array_equal(sb, sn), "cyclic file: same sketches and pairs as the baseline binary (rc=%s)" % rc)

        # C. C++ = brute-force reference
        _, s_cyc = run(new, fa, f_cyc, wd, "c_cyc")
        r_cyc, pad_cyc = ref_sketches(reads, cyc, "cyclic")
        check(np.array_equal(s_cyc, r_cyc), "cyclic masks: C++ sketches equal the reference (%d values)" % r_cyc.size)
        _, s_cp = run(new, fa, f_cp, wd, "c_cp")
        r_cp, pad_cp = ref_sketches(reads, cyc_as_perm, "perm")
        check(np.array_equal(s_cp, r_cp), "cyclic orders in permutation format: C++ equals the reference")
        _, s_rp = run(new, fa, f_rp, wd, "c_rp")
        r_rp, pad_rp = ref_sketches(reads, rand_perm, "perm")
        check(np.array_equal(s_rp, r_rp), "random 24-permutation masks: C++ equals the reference")
        check(pad_cyc.sum() > 0 and pad_rp.sum() > 0, "padding is exercised (%d and %d sketch values use it)" % (pad_cyc.sum(), pad_rp.sum()))
        check(len(set(rand_perm.ravel())) == 24, "the random masks use all 24 orders")

        # D. padding
        diff = s_cyc != s_cp
        check(np.array_equal(pad_cyc, pad_cp) and not diff[~pad_cyc].any(),
              "cyclic file vs same orders as permutations differ only where padding is used (%d of %d values differ)" % (diff.sum(), diff.size))
        check(all(PERMS[p][3] == int(np.argmax(RANK[p])) for p in range(24)), "permutation padding base is the last-ranked base")
        n_cyc_pad_wrong = sum(1 for m in range(4) if (m ^ 3) != (m + 3) % 4)
        check(n_cyc_pad_wrong == 2, "cyclic padding m ^ 3 is the last-ranked base for 2 of the 4 values of m (kept for compatibility)")

        # E. malformed files
        bad1 = os.path.join(wd, "bad_mixed.txt")
        with open(f_cyc) as a1, open(f_rp) as a2, open(bad1, "w") as fo:
            fo.write(a1.readline() + a2.readline())
        bad2 = os.path.join(wd, "bad_order.txt")
        with open(bad2, "w") as fo:
            fo.write("0012" * MAX_K + "\n")
        for name, bad in (("mixed formats", bad1), ("non-order digits", bad2)):
            r = subprocess.run([new, "--out", os.path.join(wd, "o_" + os.path.basename(bad)), "--fasta", fa, "--n_hash", "1",
                                "--max_k", str(MAX_K), "--min_k", str(MIN_K), "--mask_file", bad, "--no_rc"], capture_output=True, text=True)
            check(r.returncode != 0, "malformed mask file refused (%s)" % name)

    print("ALL PASS" if not check.failed else "SOME CHECKS FAILED")
    sys.exit(1 if check.failed else 0)


if __name__ == "__main__":
    main()
