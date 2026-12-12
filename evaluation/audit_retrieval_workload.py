#!/usr/bin/env python3
"""Independent audit of batch 45 (retrieval workload): recompute the quantities from the definitions, without keyscore.c and
without the prefix trees, and compare with the stored per-data-set JSON.

Recomputed per strand-labelled pair (key) directly from the sketches (sorting each pair's 500 grades, not counting):
  D(d)  = #keys with max over masks of the grade >= d
  K(d)  = sum over keys of #masks with grade >= d
  E(d)  = sum over keys and masks of #row pairings (1, or 2 with reverse complements) with y >= d
  Etree(d) = E(d) + sum over masks of #reads whose own two rows (read, reverse complement) have y >= d
             (every row pair sharing >= d bases in a mask is either a key pairing or such a self pair)
  U(d)  = sum over levels e >= d of Etree(e)
  six scores per key, T-th score over all keys, threshold-algorithm stop and certificate for T = 5n and T = n.

  python3 evaluation/audit_retrieval_workload.py --bin LH --fasta R.fasta --name X --rc 0|1 --json batch45/per_dataset/X.json
"""
import argparse
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lh_eval as E  # noqa: E402

M, MAX_K, MIN_K, SEED, ALPHA = 500, 32, 14, 1, 5
W01 = 0.9 ** np.arange(100)
W002 = 0.98 ** np.arange(M)


def plen(x):
    hi = (x >> np.uint64(32)).astype(np.float64)
    lo = (x & np.uint64(0xFFFFFFFF)).astype(np.float64)
    bl = np.where(hi > 0, 32 + np.frexp(hi)[1], np.frexp(lo)[1])
    return ((64 - bl) // 2).astype(np.int64)


def scores(G):
    s = -np.sort(-G, axis=1)
    return np.stack([s[:, 0], s[:, :100] @ W01, s[:, :100].mean(axis=1), s @ W002, (G >= MIN_K).sum(axis=1),
                     np.power(4.0, np.clip(G - MIN_K, 0, None)).sum(axis=1)], axis=1)


def fconst(i, v):
    return [v, v * W01.sum(), v, v * W002.sum(), M if v >= MIN_K else 0, M * 4.0 ** max(0, v - MIN_K)][i]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bin", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--rc", type=int, required=True)
    ap.add_argument("--json", required=True)
    a = ap.parse_args()
    n = len(E.read_lengths(a.fasta))
    with tempfile.TemporaryDirectory() as wd:
        cmd = [a.bin, "--out", wd, "--fasta", a.fasta, "--n_hash", str(M), "--alpha", str(ALPHA), "--n_cpu", "2",
               "--max_k", str(MAX_K), "--min_k", str(MIN_K), "--seed", str(SEED), "--mask_file", os.path.join(wd, "m.txt")]
        if not a.rc:
            cmd.append("--no_rc")
        subprocess.run(cmd, check=True, capture_output=True)
        S = np.vstack([np.array(l.split(":", 1)[1].split(), dtype=np.uint64) for l in open(os.path.join(wd, "sketches.txt"))])
    lv = range(MIN_K, MAX_K + 1)
    D = {d: 0 for d in lv}; K = {d: 0 for d in lv}; Ecount = {d: 0 for d in lv}
    allsc, allmax = [], []
    for i in range(n - 1):
        j = np.arange(i + 1, n)
        combos = [[(S[i], S[j])]] if not a.rc else [[(S[i], S[j]), (S[i + n], S[j + n])], [(S[i], S[j + n]), (S[i + n], S[j])]]
        for cs in combos:
            Ys = [plen(np.bitwise_xor(x, y)) for x, y in cs]
            G = np.maximum.reduce(Ys) if len(Ys) > 1 else Ys[0]
            mx = G.max(axis=1)
            allmax.append(mx); allsc.append(scores(G))
            for d in lv:
                D[d] += int((mx >= d).sum()); K[d] += int((G >= d).sum()); Ecount[d] += int(sum((Y >= d).sum() for Y in Ys))
    selfp = {d: 0 for d in lv}
    if a.rc:
        ys = plen(np.bitwise_xor(S[:n], S[n:]))
        for d in lv:
            selfp[d] = int((ys >= d).sum())
    Etree = {d: Ecount[d] + selfp[d] for d in lv}
    U = {d: sum(Etree[e] for e in lv if e >= d) for d in lv}
    sc = np.vstack(allsc); mx = np.concatenate(allmax)
    ref = json.load(open(a.json))
    rl = {r["level"]: r for r in ref["levels"]}
    bad = []
    for d in lv:
        for key, val in (("D", D[d]), ("K", K[d]), ("E", Ecount[d]), ("Etree", Etree[d]), ("U", U[d])):
            if rl[d][key] != val:
                bad.append((key, d, rl[d][key], val))
    names = ["maxy", "expdecay_0.1_top100", "meantop_100", "expdecay_0.02_all", "count_ge_14", "lik"]
    for tl, T in (("T5n", int(n * ALPHA)), ("Tn", n)):
        for si, s in enumerate(names):
            x = sc[:, si].astype(np.float32).astype(np.float64)  # the stored scores are float32
            sT = float(np.sort(x)[::-1][T - 1])
            stop = None
            for d in range(MAX_K, MIN_K - 1, -1):
                xs = np.sort(x[mx >= d])[::-1]
                if len(xs) >= T and xs[T - 1] >= fconst(si, d - 1):
                    stop = d
                    break
            r = ref["scores"][tl][s]
            if abs(r["sT_all"] - sT) > 1e-3 * max(1.0, abs(sT)) or r["stop_level"] != stop:
                bad.append((tl, s, (r["sT_all"], r["stop_level"]), (sT, stop)))
    print(a.name, "n", n, "mismatches:", len(bad))
    for b in bad[:20]:
        print("  ", b)


if __name__ == "__main__":
    main()
