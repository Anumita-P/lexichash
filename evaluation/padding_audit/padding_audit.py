"""Padding audit: code-level facts checked on hand-built and random synthetic reads only (no real data).

Question (review of 15 Dec 2026): can the end-of-read padding in hash_val produce false or artificially long matches,
and under which masks?

Run:  python3 padding_audit.py <sketch-speed checkout> <out_dir>
It compiles evaluation/pf_groups/sketch_positions.cpp against the unchanged reference C++ of branch sketch-speed,
and imports the unchanged original Python (LexicHash-main) for the hand-built cases and a value cross-check.
"""
import os, sys, json, subprocess
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SPEED, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, os.path.join(REPO, "LexicHash-main"))
from LexicHash import LexicHash as LH  # original code, unchanged

K, MINK = 32, 14
LH.MAX_K, LH.MIN_K = K, MINK
B2I = {"A": 0, "T": 1, "G": 2, "C": 3}
I2B = "ATGC"
COMP = {"A": "T", "T": "A", "G": "C", "C": "G"}
res = {}


def rc(s):
    return "".join(COMP[c] for c in reversed(s))


def plen(x):
    """Leading equal bases of two 32-base values, given their XOR (uint64 array)."""
    x = np.asarray(x, dtype=np.uint64)
    y = np.zeros(x.shape, np.int16)
    for k in range(32):
        y += ((x >> np.uint64(62 - 2 * k)) == 0)
    return y


def py_val(seq, mask):
    return LH.lexicographic_first(np.array([B2I[c] for c in seq]), np.array(mask))


def val_bases(v):
    return "".join(I2B[(int(v) >> (2 * (K - 1 - i))) & 3] for i in range(K))


# ------------------------------------------------------------------ 1. rank of the padding base
rank = {I2B[m]: ((m ^ 3) - m) % 4 for m in range(4)}  # (pad - m) mod 4, the cyclic rank used by extend_candidates
res["pad_base_and_rank_cyclic"] = {I2B[m]: {"pad": I2B[m ^ 3], "rank": rank[I2B[m]]} for m in range(4)}

# ------------------------------------------------------------------ 2. hand-built cases (original Python)
rng = np.random.default_rng(7)
mask = list(rng.integers(0, 4, K))
m0 = I2B[mask[0]]
others = [c for c in "ACGT" if c != m0]


def filler(n, r):
    return "".join(r.choice(others) for _ in range(n))  # never contains the mask's first base: no competing start


t = 20
plant = "".join(I2B[b] for b in mask[:t])  # matches the mask on its first t bases
pad = "".join(I2B[b ^ 3] for b in mask[t:])  # what hash_val appends
r1 = np.random.default_rng(1)
A = filler(30, r1) + plant  # pick at the start of the plant, t = 20 real bases, 12 padded
A2 = filler(45, r1) + plant  # different read, same last 20 bases
Bx = filler(30, r1) + plant + pad + filler(10, r1)  # continues with exactly the padding bases
alt = "".join(next(c for c in "ACGT" if c != p) for p in pad)  # differs from the padding at every position
Bn = filler(30, r1) + plant + alt + filler(10, r1)
vals = {k: py_val(s, mask) for k, s in dict(A=A, A2=A2, Bx=Bx, Bn=Bn).items()}
yv = lambda a, b: int(plen(np.uint64(vals[a]) ^ np.uint64(vals[b])))
res["hand_built"] = {
    "mask": "".join(I2B[b] for b in mask), "real_bases_t": t,
    "A_value_bases": val_bases(vals["A"]), "A_tail_is_padding": val_bases(vals["A"])[t:] == pad,
    "y(A, A2) both padded, 20 real bases shared": yv("A", "A2"),
    "y(A, Bx) B continues with the padding bases": yv("A", "Bx"),
    "y(A, Bn) B continues with other bases": yv("A", "Bn"),
}

# ------------------------------------------------------------------ 3. random synthetic data (reference C++)
binp = os.path.join(OUT, "sketch_positions")
subprocess.run(["g++", "-O3", "-std=c++17", "-fopenmp", "-o", binp,
                os.path.join(REPO, "evaluation", "pf_groups", "sketch_positions.cpp"),
                "-I", os.path.join(SPEED, "mycode"), "-lz"], check=True)
NM = 64
rm = np.random.default_rng(11)
masks = rm.integers(0, 4, size=(NM, K))
mfile = os.path.join(OUT, "masks.txt")
with open(mfile, "w") as f:
    for mk in masks:
        f.write("".join(str(b) for b in mk) + "\n")


def make_set(name, gen_len, n, lmin, lmax, seed, shared_ends=0, sub=0.0):
    r = np.random.default_rng(seed)
    G = "".join(r.choice(list("ACGT"), gen_len))
    reads, truth = [], []
    ends = r.integers(lmax, gen_len, shared_ends) if shared_ends else None
    for i in range(n):
        ln = int(r.integers(lmin, lmax + 1))
        if shared_ends:
            e = int(ends[i % shared_ends]); a = e - ln
        else:
            a = int(r.integers(0, gen_len - ln)); e = a + ln
        s = G[a:e]
        if sub:  # independent substitutions, to bring shared prefixes below 32 as in noisy reads
            hit = r.random(len(s)) < sub
            s = "".join(r.choice([c for c in "ACGT" if c != x]) if h else x for x, h in zip(s, hit))
        strand = int(r.integers(0, 2))
        reads.append(rc(s) if strand else s)
        truth.append((a, e, strand))
    fa = os.path.join(OUT, f"{name}.fa")
    with open(fa, "w") as f:
        for i, s in enumerate(reads):
            f.write(f">r{i}\n{s}\n")
    return fa, reads, truth


def run_set(name, fa, reads, truth):
    d = os.path.join(OUT, name); os.makedirs(d, exist_ok=True)
    subprocess.run([binp, fa, mfile, "1", d], check=True, capture_output=True)
    n = len(reads); rows = 2 * n
    pos = np.fromfile(os.path.join(d, "pos.bin"), np.int32).reshape(rows, NM)
    val = np.fromfile(os.path.join(d, "val.bin"), np.uint64).reshape(rows, NM)
    L = np.array([len(s) for s in reads] * 2)
    tr = L[:, None] - pos  # real bases available from the pick
    out = {"reads": n, "rows": rows, "masks": NM,
           "read_len_range": [int(L.min()), int(L.max())],
           "min_real_bases_at_pick": int(tr.min()),
           "share_of_picks_padded": float((tr < K).mean())}
    # cross-check C++ values against the original Python on the first 6 reads (both strands)
    bad = chk = padded_chk = 0
    for i in list(range(6)) + list(range(n, n + 6)):
        s = reads[i % n] if i < n else rc(reads[i % n])
        for k in range(0, NM, 4):
            chk += 1; bad += int(py_val(s, masks[k]) != int(val[i, k]))
    # plus every padded pick of the first 40 reads, so the padded branch itself is compared
    for i in [j for j in range(rows) if (j % n) < 40]:
        s = reads[i % n] if i < n else rc(reads[i % n])
        for k in np.nonzero(tr[i] < K)[0]:
            padded_chk += 1; bad += int(py_val(s, masks[k]) != int(val[i, k]))
    out["python_vs_cpp_value_checks"] = {"cells": chk + padded_chk, "of_which_padded": padded_chk, "disagreements": bad}
    # all row pairs, per mask
    iu = np.triu_indices(rows, 1)
    ra, rb = iu
    keep = (ra % n) != (rb % n)
    ra, rb = ra[keep], rb[keep]
    lo = np.minimum(ra % n, rb % n); hi = np.maximum(ra % n, rb % n)
    neg = ((ra >= n) != (rb >= n)).astype(np.int8)
    key = (lo.astype(np.int64) * n + hi) * 2 + neg
    tmin = np.minimum(tr[ra], tr[rb])  # [pairs, masks]
    yh = np.zeros((len(ra), NM), np.int16)
    for k in range(NM):
        yh[:, k] = plen(val[ra, k] ^ val[rb, k])
    yr = np.minimum(yh, tmin)  # shared prefix counted on real bases only
    m14 = yh >= MINK
    out["cells_y>=14"] = int(m14.sum())
    out["cells_where_y>=14_decided_by_padding"] = int((m14 != (yr >= MINK)).sum())
    infl = (yh > yr) & m14
    out["cells_inflated"] = int(infl.sum())
    out["cells_inflated_to_32"] = int((infl & (yh == K)).sum())
    both = (tr[ra] < K) & (tr[rb] < K)
    out["inflated_cells_both_padded"] = int((infl & both).sum())
    out["inflation_bases_hist"] = {int(v): int(c) for v, c in zip(*np.unique((yh - yr)[infl], return_counts=True))}
    # one side padded, all its real bases shared: does the hash run on past them, by mask base at the first padded spot?
    one = m14 & ((tr[ra] < K) != (tr[rb] < K)) & (yr == tmin)
    pi, pk = np.nonzero(one)
    tpos = tmin[pi, pk]
    mb = masks[pk, tpos]
    ext = (yh[pi, pk] > tpos)
    prow = np.where(tr[ra[pi], pk] < K, ra[pi], rb[pi])  # the padded row of each such cell
    ev = {}
    for r_, k_, e_ in zip(prow.tolist(), pk.tolist(), ext.tolist()):
        ev.setdefault((r_, k_), []).append(e_)
    ue = np.array([[masks[k_, tr[r_, k_]], np.mean(v)] for (r_, k_), v in ev.items()]) if ev else np.zeros((0, 2))
    # per distinct padded pick (cells sharing a pick are not independent): mean extension share, by mask base at the
    # first padded position (cyclic rank of the padding: A/G -> 3, T/C -> 1)
    out["distinct_padded_picks_with_full_real_match"] = {
        I2B[b] + f" (pad rank {rank[I2B[b]]})": [int((ue[:, 0] == b).sum()),
                                                  float(ue[ue[:, 0] == b, 1].mean()) if (ue[:, 0] == b).any() else None]
        for b in range(4)}
    out["one_side_padded_full_real_match"] = {
        I2B[b] + f" (pad rank {rank[I2B[b]]})": [int(((mb == b)).sum()), float(ext[mb == b].mean()) if (mb == b).any() else None]
        for b in range(4)}
    # pair-level score as bottom_up_pair_aggregation: max over masks and row pairs of y, for y >= MIN_K
    def score(y):
        yy = np.where(y >= MINK, y, 0).max(1)
        order = np.lexsort((-yy, key))
        k_s, y_s = key[order], yy[order]
        first = np.ones(len(k_s), bool); first[1:] = k_s[1:] != k_s[:-1]
        d = dict(zip(k_s[first].tolist(), y_s[first].tolist()))
        return {kk: v for kk, v in d.items() if v >= MINK}
    sh, sr = score(yh), score(yr)
    out["keys"] = len(sh)
    out["keys_only_with_padding"] = len(set(sh) - set(sr))
    up = [kk for kk in sh if sh[kk] > sr[kk]]
    out["keys_whose_score_rises"] = len(up)
    # truth: real overlap of the two reads' genome intervals, and strand relation
    def is_true(kk):
        neg_ = kk % 2; p = kk // 2; a_, b_ = p // n, p % n
        (a1, e1, s1), (a2, e2, s2) = truth[a_], truth[b_]
        return min(e1, e2) - max(a1, a2) >= 1 and (s1 != s2) == bool(neg_)
    out["rising_keys_true_overlap"] = sum(is_true(kk) for kk in up)
    out["score_rise_hist"] = {int(v): int(c) for v, c in zip(*np.unique([sh[kk] - sr[kk] for kk in up], return_counts=True))} if up else {}
    N = 4 * n  # top alpha*n_seq pairs with alpha = 4
    cut_h = sorted(sh.values(), reverse=True)[min(N, len(sh)) - 1]
    cut_r = sorted(sr.values(), reverse=True)[min(N, len(sr)) - 1]
    out["top_4n_cutoff_score_hash_vs_real"] = [cut_h, cut_r]
    out["keys_above_cutoff_only_because_of_padding"] = sum(1 for kk in up if sh[kk] >= cut_r > sr[kk])
    return out


sets = {
    "random_long": dict(gen_len=200_000, n=300, lmin=2000, lmax=8000, seed=21),
    "random_short": dict(gen_len=20_000, n=300, lmin=60, lmax=400, seed=22),
    "shared_ends": dict(gen_len=50_000, n=300, lmin=300, lmax=3000, seed=23, shared_ends=20),
    "random_long_sub10": dict(gen_len=200_000, n=300, lmin=2000, lmax=8000, seed=24, sub=0.10),
    "shared_ends_sub10": dict(gen_len=50_000, n=300, lmin=300, lmax=3000, seed=25, shared_ends=20, sub=0.10),
}
for nm, kw in sets.items():
    fa, reads, truth = make_set(nm, **kw)
    res[nm] = run_set(nm, fa, reads, truth)
    res[nm]["design"] = kw

with open(os.path.join(OUT, "padding_audit_results.json"), "w") as f:
    json.dump(res, f, indent=1)
print(json.dumps(res, indent=1))
