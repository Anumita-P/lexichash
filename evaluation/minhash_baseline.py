#!/usr/bin/env python3
"""RECORDS ONLY, not used in the paper (7 Dec 2026): the sketching step below is our own version, not the original code;
the paper uses the official Mash v2.3 instead (evaluation/baseline_mash.py).

MinHash baseline for the accuracy comparison (same ground truth, same metrics as the LexicHash runs).

The original LexicHash repository has a MinHash pipeline (LexicHash-main/LexicHash/MinHash.py, `run_module.py --method minhash`).
Its sketching step hashes every k-mer of every read with 500 Python-level hash functions; for 1,000 reads of 13 kb that is about
6.4e9 Python calls (hours per data set and k). This script therefore keeps the original PAIRING AND SCORING code and replaces only
the sketching by an equivalent vectorised version:

  * k-mer code  x  = the 2-bit integer of the k-mer (k <= 24), reduced modulo p = nextprime(2^30) (the prime of the original)
  * hash m      h_m(x) = (a_m * x + b_m) mod p, with a_m, b_m uniform in [0, 2^30) (as in `random_hash_func`)
  * sketch      the minimum of h_m over all k-mers of the read (and of its reverse complement with --rc)

The original uses Python's built-in hash() of the k-mer string before the linear map; the 2-bit code is a collision-free stand-in
(for k <= 24). Both are random-looking linear hashes, so the estimator is the same MinHash (tests/test_minhash_sketch.py checks that
the share of equal sketch entries estimates the Jaccard similarity of the k-mer sets). The pair list and the score are the
original's: a pair is returned when it has more than --min-n-col collisions (original default 1), score (l1 + l2) * c / (H + c)
for c colliding hash functions, H hash functions.

Two pools are evaluated, both over all C(n, 2) pairs, unscored pairs = 0, theta >= 0.2 (evaluation/lh_eval.py):
  all_returned   every pair the MinHash pipeline returns
  top_5n         the 5 * n best-scored pairs of those (the size of the LexicHash `pipeline_a5` pool)

Usage (from the repository root; --gt is a 0-based `i j a +` file, see evaluation/prepare_nctc.py):
  python3 evaluation/minhash_baseline.py --fasta reads.fasta --gt gt.txt --name NCTC1080 --ks 12 16 20 --seeds 1 2 3 \
      --n-hash 500 --procs 8 --out results/minhash_nctc/NCTC1080.csv
Output: one row per (k, seed, pool).
"""
import argparse
import csv
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import lh_eval as E  # noqa: E402

P = 1073741827  # nextprime(2**30), the prime of the original random_hash_func
CODE = np.zeros(256, dtype=np.uint8)
for _c, _v in zip("ACGT", range(4)):
    CODE[ord(_c)] = _v
    CODE[ord(_c.lower())] = _v


def seq_array(s):
    return CODE[np.frombuffer(s.encode("ascii"), dtype=np.uint8)]


def kmer_codes(arr, k):
    """Sorted unique 2-bit codes of all k-mers (non-ACGT characters count as A)."""
    if len(arr) < k:
        return np.zeros(0, dtype=np.uint64)
    n = len(arr) - k + 1
    codes = np.zeros(n, dtype=np.uint64)
    for t in range(k):
        codes = (codes << np.uint64(2)) | arr[t:t + n].astype(np.uint64)
    return np.unique(codes)


def hash_params(n_hash, seed):
    rng = np.random.RandomState(seed)
    return rng.randint(0, 2 ** 30, n_hash).astype(np.int64), rng.randint(0, 2 ** 30, n_hash).astype(np.int64)


def sketch_codes(codes, a, b, chunk=100):
    """Min-hash value of every hash function for one set of k-mer codes."""
    x = (codes % np.uint64(P)).astype(np.int64)
    out = np.empty(len(a), dtype=np.int64)
    for s in range(0, len(a), chunk):
        h = (x[:, None] * a[None, s:s + chunk] + b[None, s:s + chunk]) % P
        out[s:s + chunk] = h.min(axis=0)
    return out


def _one_read(args):
    i, s, k, a, b, rc, n = args
    arr = seq_array(s)
    if len(arr) < k:                           # too short for any k-mer: a value that matches nothing
        return i, np.full(len(a), P + 1 + i, dtype=np.int64), (np.full(len(a), P + 1 + n + i, dtype=np.int64) if rc else None)
    f = sketch_codes(kmer_codes(arr, k), a, b)
    r = sketch_codes(kmer_codes(3 - arr[::-1], k), a, b) if rc else None
    return i, f, r


def sketch_reads(seqs, k, a, b, rc, procs=1):
    n = len(seqs)
    sk = np.empty((n, len(a)), dtype=np.int64)
    sk_rc = np.empty((n, len(a)), dtype=np.int64) if rc else None
    jobs = ((i, s, k, a, b, rc, n) for i, s in enumerate(seqs))
    if procs > 1:
        from multiprocessing import Pool
        with Pool(procs) as pool:
            results = pool.imap_unordered(_one_read, jobs, chunksize=16)
            for i, f, r in results:
                sk[i] = f
                if rc:
                    sk_rc[i] = r
    else:
        for i, f, r in map(_one_read, jobs):
            sk[i] = f
            if rc:
                sk_rc[i] = r
    return sk, sk_rc


def score_array(pair_scores, n):
    """All-pairs score vector (np.triu_indices order) from the original's {(i, j, strand): score}; best strand per pair."""
    s = np.zeros(n * (n - 1) // 2)
    for (i, j, _), v in pair_scores.items():
        idx = E.pair_index(i, j, n)
        if v > s[idx]:
            s[idx] = v
    return s


def run_one(seqs, lens, y, k, seed, n_hash, rc, min_n_col, procs):
    sys.path.insert(0, os.path.join(ROOT, "LexicHash-main"))
    from LexicHash import MinHash as MH
    a, b = hash_params(n_hash, seed)
    t0 = time.time()
    sk, sk_rc = sketch_reads(seqs, k, a, b, rc, procs)
    t_sketch = time.time() - t0
    t0 = time.time()
    pairs = MH.pairwise_comparison(sk, sk_rc, lens, len(seqs), n_hash=n_hash, k=k, min_n_col=min_n_col, rc=rc, n_cpu=procs)
    t_pair = time.time() - t0
    s = score_array(pairs, len(seqs))
    out = {"all_returned": s}
    top = E.top_indices(s, 5 * len(seqs))
    s5 = np.zeros_like(s)
    s5[top] = s[top]
    out["top_5n"] = s5
    rows = []
    for pool, sv in out.items():
        m = E.evaluate_arrays(sv, y)
        m.update(dict(k=k, seed=seed, pool=pool, n_hash=n_hash, rc=int(rc), sketch_s=round(t_sketch, 1), pair_s=round(t_pair, 1)))
        rows.append(m)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--gt", required=True)
    ap.add_argument("--name", default=None)
    ap.add_argument("--ks", type=int, nargs="+", default=[12, 16, 20])
    ap.add_argument("--seeds", type=int, nargs="+", default=[1, 2, 3])
    ap.add_argument("--n-hash", type=int, default=500)
    ap.add_argument("--rc", action="store_true", help="also sketch the reverse complements (for mixed-strand data)")
    ap.add_argument("--min-n-col", type=int, default=1, help="a pair needs MORE than this many collisions (original default 1)")
    ap.add_argument("--procs", type=int, default=min(8, os.cpu_count() or 1))
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    assert all(7 <= k <= 24 for k in a.ks), "k must be between 7 and 24 (as in the original)"

    import pyfastx
    seqs = [rec[1] for rec in pyfastx.Fastx(a.fasta)]
    lens = np.array([len(s) for s in seqs])
    n = len(seqs)
    y = E.true_pair_labels(E.load_true_pairs(a.gt, lens), n)
    name = a.name or os.path.basename(a.fasta)
    rows = []
    for k in a.ks:
        for seed in a.seeds:
            for r in run_one(seqs, lens, y, k, seed, a.n_hash, a.rc, a.min_n_col, a.procs):
                r["dataset"] = name
                rows.append(r)
                print("%s k=%d seed=%d %-12s AUROC %.4f AUPRC %.4f P@n_true %.4f scored %d (sketch %.0fs, pairs %.0fs)" % (
                    name, k, seed, r["pool"], r["auroc"], r["auprc"], r["precision_at_n_true"], r["n_scored"], r["sketch_s"],
                    r["pair_s"]), flush=True)
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    cols = ["dataset", "k", "seed", "pool", "n_hash", "rc", "auroc", "auprc", "n_true", "n_scored", "recall_scored",
            "precision_at_n_true", "sketch_s", "pair_s"]
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    main()
