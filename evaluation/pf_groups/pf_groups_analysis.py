"""P. falciparum large prefix groups and selected positions (batch 46). Measurement of existing data only.

Inputs (all regenerated or produced in this batch, seed 1, same settings as batches 41-45):
  READS   /home/claude/b45/pf_reads.fasta                       2000 reads, file order = read index
  GT      LexicHash-main/data/p_falciparum/ground_truth.txt      i j alignment_length strand (0-based)
  SK      <W>/sk/sketches.txt, <W>/sk/m.txt                      lh_sa (b41) output and its masks
  POS     <W>/pos/{pos,ntie,val}.bin                             sketch_positions.cpp (reference selection code)
  PAF     <W>/mm/ava_default.paf, ava_nofilter.paf               official minimap2 2.31 -x ava-pb [-f 1000000]

Definitions follow batch 45 (retrieval_workload.py): a group is a set of >= 2 rows (reads and reverse complements) whose
sketch values in one mask share the first 14 bases; large = 10 or more rows; a sighting is a row pair of two different
reads in one group; its strand is '-' when exactly one row is a reverse complement.

Sketch values hold the raw base codes (hash_val: val = 4 val + seq[i], codes A0 T1 G2 C3), not mask ranks.
"""
import collections
import json
import os

import numpy as np

W = "/root/claude-science-work/claude-042486f3/.cache/pfpos"
READS = "/home/claude/b45/pf_reads.fasta"
GT = "/home/claude/lexichash/LexicHash-main/data/p_falciparum/ground_truth.txt"
M, MAXK, MINK, LEVEL, LARGE = 500, 32, 14, 14, 10
CODE = np.full(256, 255, np.uint8)
for c, v in zip(b"ATGC", range(4)):
    CODE[c] = v
COMP = np.array([1, 0, 3, 2], np.uint8)  # A<->T, G<->C in codes A0 T1 G2 C3
BASES = "ATGC"


# ---------------------------------------------------------------- loading
def load_reads():
    names, seqs, cur = [], [], []
    for line in open(READS):
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur)); cur = []
            names.append(line[1:].split()[0])
        else:
            cur.append(line.strip())
    seqs.append("".join(cur))
    fwd = [CODE[np.frombuffer(s.encode(), np.uint8)] for s in seqs]
    rows = fwd + [COMP[a[::-1]] for a in fwd]
    return names, seqs, rows


def load_sketches(n):
    S = np.zeros((2 * n, M), np.uint64)
    for r, line in enumerate(open(f"{W}/sk/sketches.txt")):
        S[r] = np.array(line.split(":", 1)[1].split(), dtype=np.uint64)
    return S


def load_pos(n):
    sh = (2 * n, M)
    return (np.fromfile(f"{W}/pos/pos.bin", np.int32).reshape(sh), np.fromfile(f"{W}/pos/ntie.bin", np.int32).reshape(sh),
            np.fromfile(f"{W}/pos/val.bin", np.uint64).reshape(sh))


def plen(x):
    """Shared prefix length in bases of two 64-bit values given their XOR (32 when equal)."""
    x = np.asarray(x, np.uint64)
    hi = (x >> np.uint64(32)).astype(np.float64)
    lo = (x & np.uint64(0xFFFFFFFF)).astype(np.float64)
    bl = np.where(hi > 0, 32 + np.frexp(hi)[1], np.frexp(lo)[1])
    return ((64 - bl) // 2).astype(np.int64)


def decode(v, k=MAXK):
    v = int(v)
    return "".join(BASES[(v >> (2 * (MAXK - 1 - t))) & 3] for t in range(k))


# ---------------------------------------------------------------- truth and minimap2
def load_gt(L):
    rec = collections.defaultdict(dict)  # (i,j) -> {strand: max alignment length}
    for line in open(GT):
        p = line.split()
        i, j, a = int(p[0]), int(p[1]), float(p[2])
        if i == j or a <= 0:
            continue
        lo, hi = min(i, j), max(i, j)
        s = p[3] if len(p) > 3 else "+"
        rec[(lo, hi)][s] = max(rec[(lo, hi)].get(s, 0), a)
    return rec


def load_paf(path, idx):
    """key (lo, hi, strand) -> dict(ovl=best overlap-class mapping or None, internal=n internal matches, n=n mappings).
    Overlap class by miniasm Algorithm 5 (Li 2016): internal match if overhang > min(1000, 0.8 maplen)."""
    out = {}
    for line in open(path):
        p = line.split("\t")
        q, ql, qs, qe, st, t, tl, ts, te, nm, bl = p[0], int(p[1]), int(p[2]), int(p[3]), p[4], p[5], int(p[6]), int(p[7]), int(p[8]), int(p[9]), int(p[10])
        qi, ti = idx[q], idx[t]
        if qi == ti:
            continue
        b1, e1, l1 = qs, qe, ql
        b2, e2, l2 = (ts, te, tl) if st == "+" else (tl - te, tl - ts, tl)
        overhang = min(b1, b2) + min(l1 - e1, l2 - e2)
        maplen = max(e1 - b1, e2 - b2)
        internal = overhang > min(1000, 0.8 * maplen)
        key = (min(qi, ti), max(qi, ti), st)
        d = out.setdefault(key, dict(ovl=None, internal=0, n=0, best_internal=None))
        d["n"] += 1
        m = dict(q=qi, qs=qs, qe=qe, t=ti, ts=ts, te=te, nm=nm, bl=bl, overhang=overhang, maplen=maplen)
        if internal:
            d["internal"] += 1
            if d["best_internal"] is None or bl > d["best_internal"]["bl"]:
                d["best_internal"] = m
        elif d["ovl"] is None or bl > d["ovl"]["bl"]:
            d["ovl"] = m
    return out


# ---------------------------------------------------------------- sequence context
def windows(rows, r_idx, p_idx, width=64, left=16):
    """64-base window of each (row, start) starting 16 bases before the selected position (clipped to the row)."""
    out = np.full((len(r_idx), width), 255, np.uint8)
    for t, (r, p) in enumerate(zip(r_idx, p_idx)):
        a = rows[r]
        s = max(0, min(int(p) - left, len(a) - width))
        w = a[s:s + width]
        out[t, :len(w)] = w
    return out


def dust_score(wins):
    """sdust score of each window (Morgulis et al. 2006, as in minimap2's sdust): sum over triplets of c(c-1)/2, / (l - 1)."""
    tri = wins[:, :-2].astype(np.int32) * 16 + wins[:, 1:-1] * 4 + wins[:, 2:]
    ok = (wins[:, :-2] < 4) & (wins[:, 1:-1] < 4) & (wins[:, 2:] < 4)
    tri = np.where(ok, tri, 64)
    cnt = np.zeros((len(wins), 65), np.int32)
    np.add.at(cnt, (np.repeat(np.arange(len(wins)), tri.shape[1]), tri.ravel()), 1)
    c = cnt[:, :64]
    l = ok.sum(axis=1)
    return (c * (c - 1) // 2).sum(axis=1) / np.maximum(l - 1, 1)


def tandem_frac(wins, pmax=6):
    best = np.zeros(len(wins))
    for p in range(1, pmax + 1):
        best = np.maximum(best, (wins[:, p:] == wins[:, :-p]).mean(axis=1))
    return best


def kmer_counts_and_model(rows, queries, k=LEVEL):
    """Exact occurrences of each query k-mer (k-bit packed, codes as in the sketch) over all rows (both strands), and an
    order-3 Markov expectation fitted on the same rows."""
    q = np.unique(np.asarray(queries, np.uint64))
    cnt = np.zeros(len(q), np.int64)
    four = np.zeros(256, np.int64)
    nwin = 0
    wts = (np.uint64(4) ** np.arange(k - 1, -1, -1, dtype=np.uint64))
    w4 = np.array([64, 16, 4, 1], np.int64)
    for a in rows:
        if len(a) < k:
            continue
        sw = np.lib.stride_tricks.sliding_window_view(a.astype(np.uint64), k)
        km = (sw * wts).sum(axis=1)
        nwin += len(km)
        ix = np.searchsorted(q, km)
        ix[ix == len(q)] = 0
        hit = q[ix] == km
        cnt += np.bincount(ix[hit], minlength=len(q))
        s4 = np.lib.stride_tricks.sliding_window_view(a.astype(np.int64), 4) @ w4
        four += np.bincount(s4, minlength=256)
    p4 = four / four.sum()
    tri = p4.reshape(64, 4).sum(axis=1)
    cond = p4.reshape(64, 4) / np.maximum(tri[:, None], 1e-300)

    def prob(v):
        s = [(int(v) >> (2 * (k - 1 - t))) & 3 for t in range(k)]
        pr = tri[s[0] * 16 + s[1] * 4 + s[2]]
        for t in range(3, k):
            pr *= cond[s[t - 3] * 16 + s[t - 2] * 4 + s[t - 1], s[t]]
        return pr

    exp = np.array([nwin * prob(v) for v in q])
    return q, cnt, exp, nwin


# ---------------------------------------------------------------- selected positions per strand-labelled pair
def pair_masks(S, POS, L, n, lo, hi, strand):
    """For one key, over all masks: grade y (best row pairing for this strand), and the matched segment's start in each
    read's forward coordinates (s_lo, s_hi). On a '-' key the segment of lo matches the reverse complement of that of hi."""
    if strand == "+":
        p1, p2 = (lo, hi), (lo + n, hi + n)
    else:
        p1, p2 = (lo, hi + n), (lo + n, hi)
    y1 = np.minimum(plen(S[p1[0]] ^ S[p1[1]]), 32)
    y2 = np.minimum(plen(S[p2[0]] ^ S[p2[1]]), 32)
    use2 = y2 > y1
    ra = np.where(use2, p2[0], p1[0]); rb = np.where(use2, p2[1], p1[1]); y = np.where(use2, y2, y1)
    ks = np.arange(S.shape[1])
    pa, pb = POS[ra, ks], POS[rb, ks]
    s_lo = np.where(ra < n, pa, L[lo] - pa - y)
    s_hi = np.where(rb < n, pb, L[hi] - pb - y)
    return y, s_lo, s_hi


def diag(strand, s_lo, s_hi, y):
    return s_lo - s_hi if strand == "+" else s_lo + s_hi + y


def coherence(d, w):
    """Share of the values within w of their median (1.0 when all agree); NaN for fewer than two values."""
    if len(d) < 2:
        return np.nan
    return float((np.abs(d - np.median(d)) <= w).mean())


def against_mapping(m, lo, strand, y, s_lo, s_hi):
    """Matched segments against one minimap2 mapping m (q, qs, qe, t, ts, te): inside both intervals, residual from the
    mapping's diagonal (linear interpolation; anti-diagonal on '-'), and which read's segment lies outside."""
    if m["q"] == lo:
        sq, st = s_lo, s_hi
    else:
        sq, st = s_hi, s_lo
    qs, qe, ts, te = m["qs"], m["qe"], m["ts"], m["te"]
    r = (te - ts) / max(qe - qs, 1)
    if strand == "+":
        res = st - (ts + (sq - qs) * r)
    else:
        res = (st + y) - (te - (sq - qs) * r)
    in_q = (sq >= qs) & (sq + y <= qe)
    in_t = (st >= ts) & (st + y <= te)
    return in_q, in_t, res
