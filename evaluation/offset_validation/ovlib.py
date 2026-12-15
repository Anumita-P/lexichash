"""Shared computations for the offset validation (steps 3-5). The key/offset/cluster/edge logic is the same as in
step1_noref.py (PLAN_offset_validation.md 4.2-4.5, Addendum 1); `check_against_step1` confirms it reproduces step 1."""
import gzip, os
import numpy as np
from step1_noref import read_sketches, read_pool, cells_for_mask, K, MINK, GAPS  # noqa: F401


def key_offsets(d):
    """Per (key, mask) chosen cell with its offset. Returns a dict of arrays and per-key arrays."""
    S = read_sketches(os.path.join(d, "sketches.txt"))
    rows, H = S.shape
    n = rows // 2
    POS = np.fromfile(os.path.join(d, "pos.bin"), np.int32).reshape(rows, H)
    L = np.fromfile(os.path.join(d, "len.bin"), np.int32).astype(np.int64)
    pool = read_pool(os.path.join(d, "pairwise_results.txt"))
    K_lo, K_hi, K_neg, K_m, K_p, K_y, K_ra, K_rb = [], [], [], [], [], [], [], []
    for m in range(H):
        ia, ib, y = cells_for_mask(S[:, m])
        ok = (ia % n) != (ib % n)
        ia, ib, y = ia[ok], ib[ok], y[ok]
        ra_ = np.where(ia % n < ib % n, ia, ib)
        rb_ = np.where(ia % n < ib % n, ib, ia)
        neg = (ra_ >= n) != (rb_ >= n)
        K_lo.append(ra_ % n); K_hi.append(rb_ % n); K_neg.append(neg.astype(np.int8)); K_m.append(np.full(len(y), m, np.int16))
        K_p.append((ra_ >= n).astype(np.int8)); K_y.append(y); K_ra.append(ra_); K_rb.append(rb_)
    lo = np.concatenate(K_lo).astype(np.int64); hi = np.concatenate(K_hi).astype(np.int64)
    neg = np.concatenate(K_neg); mk = np.concatenate(K_m).astype(np.int64); pr = np.concatenate(K_p)
    y = np.concatenate(K_y).astype(np.int64); ra = np.concatenate(K_ra).astype(np.int64); rb = np.concatenate(K_rb).astype(np.int64)
    key = (lo * n + hi) * 2 + neg
    uk, inv = np.unique(key, return_inverse=True)
    km = inv * H + mk
    order = np.lexsort((pr, -y, km))
    first = np.r_[True, km[order][1:] != km[order][:-1]]
    sel = order[first]
    c_inv, c_m, c_y = inv[sel], mk[sel], y[sel]
    c_ra, c_rb, c_neg, c_lo, c_hi = ra[sel], rb[sel], neg[sel], lo[sel], hi[sel]
    pa, pb = POS[c_ra, c_m].astype(np.int64), POS[c_rb, c_m].astype(np.int64)
    Llo, Lhi = L[c_lo], L[c_hi]
    s_lo = np.where(c_ra < n, pa, Llo - pa - c_y)
    s_hi = np.where(c_rb < n, pb, Lhi - pb - c_y)
    D_minus = s_lo + s_hi + c_y - 1
    b2 = np.where(c_neg == 1, 2 * D_minus - (Llo + Lhi) + 2, (Llo - Lhi) - 2 * (s_lo - s_hi))
    pool_keys = np.array([(a * n + b) * 2 + g for a, b, g in pool], np.int64)
    in_pool = np.isin(uk, pool_keys)
    nm_key = np.bincount(c_inv, minlength=len(uk))
    x_hi = np.where(c_neg == 1, s_hi + c_y - 1, s_hi)  # partner of the lower read's block start s_lo
    return dict(n=n, L=L, uk=uk, in_pool=in_pool, nm_key=nm_key, c_inv=c_inv, b2=b2, x_lo=s_lo, x_hi=x_hi,
                lo_k=(uk // 2) // n, hi_k=(uk // 2) % n, neg_k=uk % 2)


def clusters(KO, g):
    """Single-linkage clusters of each key's offsets at gap g. Offsets in units of 2*b."""
    o = np.lexsort((KO["b2"], KO["c_inv"]))
    ki, bb = KO["c_inv"][o], KO["b2"][o]
    newc = np.r_[True, (ki[1:] != ki[:-1]) | (np.diff(bb) > 2 * g)]
    cid = np.cumsum(newc) - 1
    first = np.flatnonzero(newc)
    last = np.r_[first[1:] - 1, len(bb) - 1]
    csize = np.bincount(cid)
    ckey = ki[newc]
    cmin, cmax = bb[first], bb[last]
    # cluster medians (numpy.median) in 2b units
    cmed = np.array([np.median(bb[f:l + 1]) for f, l in zip(first, last)]) if len(first) else np.zeros(0)
    nuk = len(KO["uk"])
    n_cl = np.bincount(ckey, minlength=nuk)
    n_cl2 = np.bincount(ckey[csize >= 2], minlength=nuk)
    st = np.r_[0, np.cumsum(KO["nm_key"])[:-1]]
    return dict(order=o, bb=bb, ki=ki, cid=cid, csize=csize, ckey=ckey, cmin=cmin, cmax=cmax, cmed=cmed,
                n_cl=n_cl, n_cl2=n_cl2, st=st)


def single_cluster_edges(KO, C):
    """Single-cluster pool edges (Addendum 1 items 2, 5): {(lo, hi): (a, rep_b (bp), span (bp), key index)}."""
    n = KO["n"]
    pk = KO["in_pool"]
    single = (C["n_cl"] == 1) & (KO["nm_key"] >= 2)
    both = {}
    for kk in np.flatnonzero(pk):
        both.setdefault((int(KO["lo_k"][kk]), int(KO["hi_k"][kk])), []).append(kk)
    two = {p for p, v in both.items() if len(v) > 1}
    edge = {}
    for kk in np.flatnonzero(pk & single):
        p = (int(KO["lo_k"][kk]), int(KO["hi_k"][kk]))
        if p in two:
            continue
        vals = C["bb"][C["st"][kk]:C["st"][kk] + KO["nm_key"][kk]]
        edge[p] = (-1 if KO["neg_k"][kk] else 1, float(np.median(vals)) / 2.0, float(vals[-1] - vals[0]) / 2.0, int(kk))
    return edge, two


def triangles(edge):
    adj = {}
    for (x, y) in edge:
        adj.setdefault(x, set()).add(y); adj.setdefault(y, set()).add(x)
    out = []
    for (x, y) in edge:
        for z in adj[x] & adj[y]:
            if z > y:
                out.append((x, y, z))
    return out, adj


def compose(e1, e2):
    """(a1, b1) then (a2, b2) -> (a1 a2, a2 b1 + b2)."""
    return e1[0] * e2[0], e2[0] * e1[1] + e2[1]


# ------------------------------------------------------------------------------------------------ placements
def placements_from_paf(paf, names):
    """Placements covering >= 50% of the read: {read index: [(contig, sigma, c2, tstart, tend, primary, mapq, ident)]}.
    c2 = 2c (Addendum 3 item 1). names: read name -> index."""
    P = {}
    prim_ident = {}
    with gzip.open(paf, "rt") if paf.endswith(".gz") else open(paf) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            q = names.get(p[0])
            if q is None:
                continue
            qlen, qs, qe = int(p[1]), int(p[2]), int(p[3])
            ts, te = int(p[7]), int(p[8])
            prim = "tp:A:P" in p[12:]
            ident = int(p[9]) / max(int(p[10]), 1)
            if prim:
                prim_ident[q] = max(prim_ident.get(q, 0.0), ident)
            if (qe - qs) / qlen < 0.5:
                continue
            sig = 1 if p[4] == "+" else -1
            c2 = 2 * (ts - qs) if sig == 1 else 2 * (ts + qe - 1)
            cg = next((t[5:] for t in p[12:] if t.startswith("cg:Z:")), None)
            P.setdefault(q, []).append((p[5], sig, c2, ts, te, prim, int(p[11]), ident, cigar_blocks(cg, qs, qe, qlen, ts, sig)))
    return P, prim_ident


def cigar_blocks(cg, qs, qe, qlen, ts, sig):
    """Aligned blocks of a PAF CIGAR as arrays (q0, t0, length), q0 in read coordinates walked along the target:
    '+' : read x = q0 + i <-> genome t0 + i;  '-' : read x = q0 - i <-> genome t0 + i (q0 = the block's read position at t0)."""
    if cg is None:
        return None
    import re as _re
    q = qs if sig == 1 else qe - 1
    t = ts
    Q, T, Ln = [], [], []
    for num, op in _re.findall(r"(\d+)([MIDNSHP=X])", cg):
        l_ = int(num)
        if op in "M=X":
            Q.append(q); T.append(t); Ln.append(l_)
            q += sig * l_; t += l_
        elif op == "I":
            q += sig * l_
        elif op in "DN":
            t += l_
    return (np.array(Q, np.int64), np.array(T, np.int64), np.array(Ln, np.int64), sig)


def genome_of(blocks, x):
    """Genome position of read base x (nearest aligned base inside insertions); None outside the alignment."""
    Q, T, Ln, sig = blocks
    if sig == 1:
        if x < Q[0] or x > Q[-1] + Ln[-1] - 1:
            return None
        i = np.searchsorted(Q, x, side="right") - 1
        off = x - Q[i]
        return int(T[i] + min(off, Ln[i] - 1))
    # '-': Q decreasing along the walk
    if x > Q[0] or x < Q[-1] - Ln[-1] + 1:
        return None
    i = np.searchsorted(-Q, -x, side="right") - 1
    off = Q[i] - x
    return int(T[i] + min(off, Ln[i] - 1))


def read_of(blocks, G):
    """Read position of genome base G (nearest aligned base inside deletions); None outside the alignment."""
    Q, T, Ln, sig = blocks
    if G < T[0] or G > T[-1] + Ln[-1] - 1:
        return None
    i = np.searchsorted(T, G, side="right") - 1
    off = min(G - T[i], Ln[i] - 1)
    return int(Q[i] + sig * off)


def placements_from_tsv(tsv, names, L):
    """One interval per read (contig, start, end, strand): read midpoint <-> interval midpoint,
    2c = (start + end - 1) - sigma (L - 1). Every listed read counts as uniquely placed (no MAPQ in these tables)."""
    P = {}
    with open(tsv) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(hdr)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            q = names.get(p[ix["read"]])
            if q is None:
                continue
            s, e = int(p[ix["start"]]), int(p[ix["end"]])
            sig = 1 if p[ix["strand"]] == "+" else -1
            c2 = (s + e - 1) - sig * (int(L[q]) - 1)
            P[q] = [(p[ix["contig"]], sig, c2, s, e, True, 60, 1.0, None)]
    return P, {}


def unique_reads(P):
    return {q for q, v in P.items() if len(v) == 1 and v[0][5] and v[0][6] >= 30}


def truth_labels(P, L, lo, hi, require_overlap=True):
    """Truth labels (a, 2b) for reads lo, hi (Addendum 3 item 2)."""
    out = []
    for (ct1, s1, c1, ts1, te1, *_r1) in P.get(lo, []):
        for (ct2, s2, c2, ts2, te2, *_r2) in P.get(hi, []):
            if ct1 != ct2:
                continue
            if require_overlap and (min(te1, te2) - max(ts1, ts2) <= 0):
                continue
            a = s1 * s2
            b2 = a * (int(L[lo]) - 1) - (int(L[hi]) - 1) + s2 * (c1 - c2)
            out.append((a, b2))
    return out


def local_truth(P, L, lo, hi, x_lo):
    """Local CIGAR truth labels (a, 2b) of reads lo, hi at lower-read base x_lo (Addendum 4), over placement pairs."""
    out = []
    for pl in P.get(lo, []):
        if pl[8] is None:
            continue
        G = genome_of(pl[8], int(x_lo))
        if G is None:
            continue
        for ph in P.get(hi, []):
            if ph[8] is None or ph[0] != pl[0]:
                continue
            xh = read_of(ph[8], G)
            if xh is None:
                continue
            a = pl[1] * ph[1]
            b2 = (2 * xh - (int(L[hi]) - 1)) - a * (2 * int(x_lo) - (int(L[lo]) - 1))
            out.append((a, b2))
    return out


def gpos_verdict(P, lo, hi, x_lo, x_hi, a, g):
    """Addendum 5: True / False / None (unknown) for a matched base pair (x_lo in read lo, x_hi in read hi)."""
    known = False
    for pl in P.get(lo, []):
        if pl[8] is None:
            continue
        Gl = genome_of(pl[8], int(x_lo))
        if Gl is None:
            continue
        for ph in P.get(hi, []):
            if ph[8] is None:
                continue
            Gh = genome_of(ph[8], int(x_hi))
            if Gh is None:
                continue
            known = True
            if ph[0] == pl[0] and pl[1] * ph[1] == a and abs(Gl - Gh) <= g:
                return True
    return False if known else None


def agrees(a, b2, labels, g):
    return any(a == ta and abs(b2 - tb) <= 2 * g for ta, tb in labels)


def read_names(fasta):
    names = []
    with open(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                names.append(line[1:].split()[0])
    return {nm: i for i, nm in enumerate(names)}


# ------------------------------------------------------------------------------------------------ repeat content
_M1, _M2 = np.uint64(0xBF58476D1CE4E5B9), np.uint64(0x94D049BB133111EB)


def _mix(x):
    x = x ^ (x >> np.uint64(30)); x = x * _M1
    x = x ^ (x >> np.uint64(27)); x = x * _M2
    return x ^ (x >> np.uint64(31))


def _mix2(a, b):
    return _mix(a * np.uint64(0x9E3779B97F4A7C15) ^ _mix(b + np.uint64(0x632BE59BD9B4E019)))


class _Strand:
    """Hashes of all windows of one sequence: exact 2-bit code for 32 bases, then doubling levels 64, 128, ...
    A window of length k >= 32 hashes as mix2(h_p(i), h_p(i + k - p)) with p the largest level <= k (p >= k/2, so the two
    sub-windows cover it)."""

    def __init__(self, codes):
        self.c = codes
        self.n = len(codes)
        bad = (codes > 3).astype(np.int64)
        self.cb = np.r_[0, np.cumsum(bad)]
        c = np.where(codes > 3, 0, codes).astype(np.uint64)
        m = self.n - 32 + 1
        code = np.zeros(max(m, 0), np.uint64)
        for t in range(32):
            code = (code << np.uint64(2)) | c[t:t + m]
        self.lv = {32: _mix(code)}

    def level(self, p):
        if p not in self.lv:
            h = self.level(p // 2)
            m = self.n - p + 1
            self.lv[p] = _mix2(h[:m], h[p // 2:p // 2 + m]) if m > 0 else np.zeros(0, np.uint64)
        return self.lv[p]

    def windows(self, k):
        p = 32
        while p * 2 <= k:
            p *= 2
        m = self.n - k + 1
        if m <= 0:
            return np.zeros(0, np.uint64), np.zeros(0, bool)
        h = self.level(p)
        hk = _mix2(h[:m], h[k - p:k - p + m]) if k != p else h[:m]
        i = np.arange(m)
        ok = (self.cb[i + k] - self.cb[i]) == 0
        return hk, ok


def repeat_stats(fasta):
    """Share of canonical 32-mers that occur >= 2 times; longest exact repeat on either strand (binary search on k)."""
    op = gzip.open if fasta.endswith(".gz") else open
    seqs, cur = [], []
    with op(fasta, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur:
                    seqs.append("".join(cur)); cur = []
            else:
                cur.append(line.strip().upper())
    if cur:
        seqs.append("".join(cur))
    lut = np.full(256, 9, np.uint8)
    for i, ch in enumerate("ACGT"):
        lut[ord(ch)] = i
    comp = np.array([3, 2, 1, 0] + [9] * 252, np.uint8)  # codes A=0 C=1 G=2 T=3: A<->T, C<->G
    pairs = []
    for s in seqs:
        c = lut[np.frombuffer(s.encode(), np.uint8)]
        pairs.append((_Strand(c), _Strand(comp[c][::-1])))

    def canonical(k):
        out = []
        for f, r in pairs:
            hf, okf = f.windows(k)
            hr, okr = r.windows(k)
            if len(hf) == 0:
                continue
            can = np.minimum(hf, hr[::-1])
            out.append(can[okf])
        return np.concatenate(out) if out else np.zeros(0, np.uint64)

    can = canonical(32)
    _, cnt = np.unique(can, return_counts=True)
    share = float(cnt[cnt >= 2].sum() / max(len(can), 1))

    def rep(k):
        c_ = canonical(k)
        return len(c_) > len(np.unique(c_))

    if not rep(32):
        return share, 0
    lo = 32
    hi = 64
    maxlen = max(len(s) for s in seqs)
    while hi <= maxlen and rep(hi):
        lo, hi = hi, hi * 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if rep(mid):
            lo = mid
        else:
            hi = mid
    return share, lo
