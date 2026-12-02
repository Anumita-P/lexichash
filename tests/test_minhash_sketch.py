#!/usr/bin/env python3
"""Checks of the vectorised MinHash sketch in evaluation/minhash_baseline.py. Run from the repository root:
    python3 tests/test_minhash_sketch.py
1. the sketch equals the definition (minimum over all k-mers of (a * code + b) mod p), computed by a plain loop;
2. the share of equal sketch entries of two reads estimates the Jaccard similarity of their k-mer sets (within 4 standard errors);
3. the reverse-complement sketch of a read equals the forward sketch of its reverse complement string;
4. the original pairing code returns a pair of overlapping reads and not an unrelated read.
"""
import os
import sys

sys.dont_write_bytecode = True
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "evaluation"))
import numpy as np  # noqa: E402
import minhash_baseline as B  # noqa: E402

rng = np.random.RandomState(7)
comp = {"A": "T", "C": "G", "G": "C", "T": "A"}


def rand_seq(n):
    return "".join(rng.choice(list("ACGT"), n))


def revcomp(s):
    return "".join(comp[c] for c in reversed(s))


def code_of(kmer):
    v = 0
    for c in kmer:
        v = v * 4 + "ACGT".index(c)
    return v


k, H = 12, 400
a, b = B.hash_params(H, 3)

# 1. definition
s = rand_seq(300)
sk = B.sketch_codes(B.kmer_codes(B.seq_array(s), k), a, b)
naive = np.array([min((int(a[m]) * (code_of(s[i:i + k]) % B.P) + int(b[m])) % B.P for i in range(len(s) - k + 1)) for m in range(H)])
assert (sk == naive).all(), "sketch differs from the definition"

# 2. Jaccard estimate
base = rand_seq(3000)
other = base[:2000] + rand_seq(1000)                       # shares about two thirds of the k-mers
ka, kb = set(B.kmer_codes(B.seq_array(base), k).tolist()), set(B.kmer_codes(B.seq_array(other), k).tolist())
J = len(ka & kb) / len(ka | kb)
sa, sb = (B.sketch_codes(B.kmer_codes(B.seq_array(x), k), a, b) for x in (base, other))
est = float((sa == sb).mean())
se = (J * (1 - J) / H) ** 0.5
assert abs(est - J) < 4 * se, "estimate %.3f, Jaccard %.3f, se %.3f" % (est, J, se)

# 3. reverse complement
sk_f, sk_rc = B.sketch_reads([s], k, a, b, rc=True)
assert (sk_rc[0] == B.sketch_codes(B.kmer_codes(B.seq_array(revcomp(s)), k), a, b)).all()

# 4. pairing code of the original: reads 0 and 1 overlap, read 2 is unrelated
r0 = rand_seq(4000)
reads = [r0, r0[1500:] + rand_seq(1500), rand_seq(4000)]
lens = np.array([len(x) for x in reads])
sk, _ = B.sketch_reads(reads, 16, *B.hash_params(300, 1), rc=False)
sys.path.insert(0, os.path.join(ROOT, "LexicHash-main"))
from LexicHash import MinHash as MH  # noqa: E402
pairs = MH.pairwise_comparison(sk, None, lens, 3, n_hash=300, k=16, min_n_col=1, rc=False, n_cpu=1)
keys = {(i, j) for (i, j, _) in pairs}
assert (0, 1) in keys and (0, 2) not in keys and (1, 2) not in keys, keys
print("estimate %.3f vs Jaccard %.3f (se %.3f); returned pairs %s" % (est, J, se, sorted(keys)))
print("PASS")
