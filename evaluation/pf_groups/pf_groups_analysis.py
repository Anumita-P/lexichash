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


# ---------------------------------------------------------------- batches 47-48: reusable per-run summaries
LH = "/home/claude/b41/lh_sa"


def run_sketch(fasta, outdir, seed=None, mask_file=None):
    """Seed-s sketches with the batch-41 binary (same settings as batches 41-46). With mask_file existing, its masks are
    loaded (the binary loads a mask file that exists, else draws masks from --seed and saves them there)."""
    import subprocess
    os.makedirs(outdir, exist_ok=True)
    mf = mask_file or f"{outdir}/m.txt"
    cmd = [LH, "--out", outdir, "--fasta", fasta, "--n_hash", str(M), "--alpha", "5", "--n_cpu", "2", "--max_k", str(MAXK),
           "--min_k", str(MINK), "--mask_file", mf] + (["--seed", str(seed)] if seed is not None else [])
    subprocess.run(cmd, check=True, capture_output=True)
    nrow = sum(1 for _ in open(f"{outdir}/sketches.txt"))
    S = np.zeros((nrow, M), np.uint64)
    for r, line in enumerate(open(f"{outdir}/sketches.txt")):
        S[r] = np.array(line.split(":", 1)[1].split(), dtype=np.uint64)
    masks = [[int(c) for c in line.strip()] for line in open(mf)]
    return S, masks, mf


def level_groups(S, n, level=LEVEL, large=LARGE):
    """Large groups (>= large rows sharing `level` bases in one mask) and their sightings (row pairs of different reads)."""
    G = []
    sm, sa, sb, sg = [], [], [], []
    small_groups = small_sight = 0
    size_hist = collections.Counter()
    for k in range(S.shape[1]):
        v = S[:, k] >> np.uint64(2 * (MAXK - level))
        uq, inv, cnt = np.unique(v, return_inverse=True, return_counts=True)
        inv = inv.ravel()
        for gi in np.flatnonzero(cnt >= 2):
            size_hist[int(cnt[gi])] += 1
            mem = np.flatnonzero(inv == gi)
            x1, x2 = np.triu_indices(len(mem), 1)
            a, b = mem[x1], mem[x2]
            keep = (a % n) != (b % n)
            if cnt[gi] < large:
                small_groups += 1; small_sight += int(keep.sum()); continue
            gid = len(G); G.append((k, int(uq[gi]), mem))
            sm.append(np.full(keep.sum(), k, np.int32)); sa.append(a[keep]); sb.append(b[keep]); sg.append(np.full(keep.sum(), gid, np.int32))
    cat = (lambda x: np.concatenate(x) if x else np.zeros(0, np.int64))
    return G, cat(sm), cat(sa), cat(sb), cat(sg), small_groups, small_sight, size_hist


def pref_at_counts(masks, upto=14):
    return np.array([sum(1 for t in range(upto) if m[t] in (0, 1)) for m in masks])


def group_summary(label, G, sm, n, masks, rows_for_counts=None):
    """One summary row: groups, sightings, size quantiles, per-mask volume concentration and its link to A/T preference."""
    vol = np.bincount(sm, minlength=M).astype(float)
    pa = pref_at_counts(masks)
    srt = np.sort(vol)[::-1]
    gsz = np.array([len(g[2]) for g in G]) if G else np.zeros(1)
    from scipy.stats import spearmanr
    row = dict(run=label, large_groups=len(G), sightings=int(len(sm)), group_rows_median=float(np.median(gsz)), group_rows_p90=float(np.percentile(gsz, 90)),
               group_rows_max=int(gsz.max()), top5_mask_share=float(srt[:5].sum() / max(vol.sum(), 1)), masks_with_any=int((vol > 0).sum()),
               spearman_vol_vs_AT=float(spearmanr(pa, vol).correlation))
    for a, b in ((0, 5), (6, 7), (8, 9), (10, 14)):
        sel = (pa >= a) & (pa <= b)
        row[f"median_vol_AT{a}-{b}"] = float(np.median(vol[sel])) if sel.any() else np.nan
    return row, vol


def setup_base():
    """Reload everything batch 46 used (reads, seed-1 sketches and positions, truth, default minimap2 chains)."""
    g = {}
    g["names"], g["seqs"], g["rows"] = load_reads()
    n = len(g["seqs"]); g["n"] = n; g["L"] = np.array([len(s) for s in g["seqs"]])
    g["S"] = load_sketches(n); g["POS"], g["NTIE"], g["VAL"] = load_pos(n)
    g["masks1"] = [[int(c) for c in line.strip()] for line in open(f"{W}/sk/m.txt")]
    g["idx"] = {nm: i for i, nm in enumerate(g["names"])}
    return g


def paf_best_by_score(path, idx):
    out = {}
    for line in open(path):
        p = line.rstrip("\n").split("\t"); qi, ti = idx[p[0]], idx[p[5]]
        if qi == ti:
            continue
        tg = dict((x[:2], x[5:]) for x in p[12:])
        ql, qs, qe, tl, ts, te = int(p[1]), int(p[2]), int(p[3]), int(p[6]), int(p[7]), int(p[8])
        b2, e2 = (ts, te) if p[4] == "+" else (tl - te, tl - ts)
        oh = min(qs, b2) + min(ql - qe, tl - e2); ml = max(qe - qs, e2 - b2)
        rec = dict(q=qi, qs=qs, qe=qe, t=ti, ts=ts, te=te, bl=int(p[10]), cm=int(tg.get("cm", 0)), s1=int(tg.get("s1", 0)), rel=oh / ml, maplen=ml, strand=p[4])
        for key in ((min(qi, ti), max(qi, ti), p[4]), (min(qi, ti), max(qi, ti))):
            if key not in out or rec["s1"] > out[key]["s1"]:
                out[key] = rec
    return out


def classify_sightings(slo, shi, sst, sg, slc, gratio, REC, BD, supp=1000, ratio_lo=3.0, ratio_hi=10.0):
    """Batch-46 rules (Section 2 of its README), unchanged."""
    cat = np.empty(len(slo), dtype=object)
    oth = {"+": "-", "-": "+"}
    gr = gratio[sg]
    for t in range(len(slo)):
        lo, hi, s = int(slo[t]), int(shi[t]), sst[t]
        rec = REC.get((lo, hi), {})
        if s in rec:
            cat[t] = "recorded_overlap"; continue
        m = BD.get((lo, hi, s))
        if m is not None and m["s1"] >= supp:
            cat[t] = "missed_overlap" if m["rel"] <= 1 else ("shared_repeat_aligned" if m["rel"] > 2 else "ambiguous"); continue
        mo = BD.get((lo, hi, oth[s]))
        if oth[s] in rec or (mo is not None and mo["s1"] >= supp):
            cat[t] = "ambiguous"; continue
        if slc[t]:
            cat[t] = "low_complexity"
        elif gr[t] >= ratio_hi:
            cat[t] = "repeat_unaligned"
        elif gr[t] < ratio_lo:
            cat[t] = "composition"
        else:
            cat[t] = "unexplained"
    return cat


def key_positional(ku, S, POS, L, n):
    """Matching masks (>= 14 shared bases), longest shared prefix and offset coherence (share within 500 bp of the median
    offset, keys with >= 2 matching masks) for strand-labelled keys (lo, hi, neg)."""
    N14 = np.zeros(len(ku), np.int16); COH = np.full(len(ku), np.nan); MAXY = np.zeros(len(ku), np.int8)
    for c0 in range(0, len(ku), 20000):
        blk = ku[c0:c0 + 20000]; lo, hi, neg = blk[:, 0], blk[:, 1], blk[:, 2].astype(bool)
        a1 = lo.copy(); b1 = np.where(neg, hi + n, hi); a2 = lo + n; b2 = np.where(neg, hi, hi + n)
        y1 = np.minimum(plen(S[a1] ^ S[b1]), 32); y2 = np.minimum(plen(S[a2] ^ S[b2]), 32)
        u2 = y2 > y1; y = np.where(u2, y2, y1)
        ra = np.where(u2, a2[:, None], a1[:, None]); rb = np.where(u2, b2[:, None], b1[:, None])
        ks_ = np.arange(S.shape[1])[None, :]
        pa, pb = POS[ra, ks_], POS[rb, ks_]
        s_lo = np.where(ra < n, pa, L[lo][:, None] - pa - y); s_hi = np.where(rb < n, pb, L[hi][:, None] - pb - y)
        d = np.where(neg[:, None], s_lo + s_hi + y, s_lo - s_hi).astype(np.float64)
        mt = y >= MINK; n14 = mt.sum(1)
        dm = np.where(mt & (n14[:, None] >= 2), d, np.nan)
        with np.errstate(all="ignore"):
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                med = np.nanmedian(dm, axis=1)
        within = (np.abs(dm - med[:, None]) <= 500) & mt
        N14[c0:c0 + 20000] = n14; MAXY[c0:c0 + 20000] = y.max(1)
        COH[c0:c0 + 20000] = np.where(n14 >= 2, within.sum(1) / np.maximum(n14, 1), np.nan)
    return N14, COH, MAXY


def seed_run(seed, base, REC, BD, TRUE, outdir, label=None):
    """Batch 48: the batch-46 measurements for one mask seed, with batch-46 thresholds unchanged."""
    import subprocess, json
    n, L, rows = base["n"], base["L"], base["rows"]
    os.makedirs(outdir, exist_ok=True)
    mf = f"{outdir}/m.txt"
    if os.path.exists(mf):
        os.remove(mf)
    S, masks, _ = run_sketch(READS, f"{outdir}/sk", seed=seed, mask_file=mf)
    pdir = f"{outdir}/pos"; os.makedirs(pdir, exist_ok=True)
    subprocess.run([f"{W}/sketch_positions", READS, mf, "1", pdir], check=True, capture_output=True, env={**os.environ, "OMP_NUM_THREADS": "2"})
    sh = (2 * n, M)
    POS = np.fromfile(f"{pdir}/pos.bin", np.int32).reshape(sh); VAL = np.fromfile(f"{pdir}/val.bin", np.uint64).reshape(sh)
    out = dict(seed=seed, values_equal_stored=int((VAL == S).sum()), cells=int(S.size))
    G, sm, sa, sb, sg, sgn, sgsn, hist = level_groups(S, n)
    row, vol = group_summary(label or f"seed {seed}", G, sm, n, masks); row.update(small_groups=sgn, small_sightings=sgsn)
    out.update(row)
    for t in (25, 50, 100):
        out[f"groups_ge{t}"] = int(sum(c for sz, c in hist.items() if sz >= t))
    out["masks_AT_ge10"] = int((pref_at_counts(masks) >= 10).sum())
    # sequence context of large-group cells and group 14-mer over-representation
    cell = np.unique(np.concatenate([g[2].astype(np.int64) * M + g[0] for g in G]))
    cr, ck = cell // M, cell % M
    wins = windows(rows, cr, POS[cr, ck]); lc_cell = (dust_score(wins) >= 20) | (tandem_frac(wins) >= 0.8)
    q, qcnt, qexp, _ = kmer_counts_and_model(rows, [g[1] for g in G])
    gv = np.array([g[1] for g in G], np.uint64); ii = np.searchsorted(q, gv)
    gratio = qcnt[ii] / qexp[ii]
    slo, shi = np.minimum(sa % n, sb % n), np.maximum(sa % n, sb % n)
    sst = np.where((sa >= n) != (sb >= n), "-", "+")
    slc = lc_cell[np.searchsorted(cell, sa.astype(np.int64) * M + sm)] | lc_cell[np.searchsorted(cell, sb.astype(np.int64) * M + sm)]
    cat = classify_sightings(slo, shi, sst, sg, slc, gratio, REC, BD)
    cs = collections.Counter(cat)
    order = np.argsort(sg, kind="stable"); bounds = np.searchsorted(sg[order], np.arange(len(G) + 1))
    glab = []
    for gi in range(len(G)):
        cc = collections.Counter(cat[order[bounds[gi]:bounds[gi + 1]]]); top, nt = cc.most_common(1)[0]
        glab.append(top if nt / sum(cc.values()) >= 0.5 else "mixed")
    cg = collections.Counter(glab)
    CATS_ = ["recorded_overlap", "missed_overlap", "shared_repeat_aligned", "ambiguous", "low_complexity", "repeat_unaligned", "composition", "unexplained"]
    for c in CATS_:
        out[f"sight_{c}"] = cs[c] / max(len(cat), 1); out[f"group_{c}"] = cg[c] / max(len(G), 1)
    out["group_mixed"] = cg["mixed"] / max(len(G), 1)
    # keys, matching masks and offset coherence
    kk = np.stack([slo, shi, (sst == "-").astype(np.int64)], 1)
    ku, kinv = np.unique(kk, axis=0, return_inverse=True)
    N14, COH, MAXY = key_positional(ku, S, POS, L, n)
    kstr = np.where(ku[:, 2] == 1, "-", "+")
    tsel = np.array([(int(a), int(b), s) in TRUE for (a, b, _), s in zip(ku, kstr)])
    rec = np.array([s in REC.get((int(a), int(b)), {}) for (a, b, _), s in zip(ku, kstr)])
    uns = ~rec
    out.update(keys=len(ku), truth_keys=int(tsel.sum()))
    for lab, sel in (("truth", tsel), ("unsupported", uns)):
        m2 = sel & (N14 >= 2)
        out[f"{lab}_share_ge2"] = float(np.mean(N14[sel] >= 2)); out[f"{lab}_share_ge5"] = float(np.mean(N14[sel] >= 5))
        out[f"{lab}_n14_median"] = float(np.median(N14[sel]))
        out[f"{lab}_coherent_given_ge2"] = float(np.mean(COH[m2] >= 0.8)); out[f"{lab}_keys_ge2"] = int(m2.sum())
    # incremental value of coherence (5-fold cross-validated logistic models, keys with >= 2 matching masks)
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from sklearn.pipeline import make_pipeline
    from sklearn.model_selection import StratifiedKFold, cross_val_predict
    from sklearn.metrics import average_precision_score, roc_auc_score
    lo_, hi_ = ku[:, 0], ku[:, 1]
    m2 = (N14 >= 2) & (tsel | uns)
    y = tsel[m2].astype(int)
    Xb = np.column_stack([np.log(N14[m2]), MAXY[m2], np.log(L[lo_[m2]]), np.log(L[hi_[m2]])]); Xc = np.column_stack([Xb, COH[m2]])
    cv = StratifiedKFold(5, shuffle=True, random_state=0)
    for lab, X, sel in (("all_base", Xb, None), ("all_coh", Xc, None), ("n2to9_base", Xb, N14[m2] <= 9), ("n2to9_coh", Xc, N14[m2] <= 9)):
        Xs, ys = (X, y) if sel is None else (X[sel], y[sel])
        pr = cross_val_predict(make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000)), Xs, ys, cv=cv, method="predict_proba")[:, 1]
        out[f"auprc_{lab}"] = float(average_precision_score(ys, pr)); out[f"auroc_{lab}"] = float(roc_auc_score(ys, pr))
    np.savez(f"{outdir}/keys_positional.npz", ku=ku, N14=N14, COH=COH, MAXY=MAXY, tsel=tsel, rec=rec)
    np.save(f"{outdir}/per_mask_volume.npy", vol)
    json.dump(out, open(f"{outdir}/summary.json", "w"), indent=1)
    return out


# ---------------------------------------------------------------- batch 49: reference coordinates for groups
import re as _re
_CIG = _re.compile(r"(\d+)([MIDNSHP=X])")


def load_ref_paf(path, idx):
    """Alignments of reads to the reference (PAF with cg). Per read: list of dicts with aligned blocks for projection."""
    by_read = collections.defaultdict(list)
    for line in open(path):
        p = line.rstrip("\n").split("\t")
        tg = dict((x[:2], x[5:]) for x in p[12:])
        if "cg" not in tg:
            continue
        r = idx[p[0]]
        a = dict(qs=int(p[2]), qe=int(p[3]), strand=p[4], chrom=p[5], ts=int(p[7]), te=int(p[8]), mapq=int(p[11]), tp=tg.get("tp", "?"))
        qb, tb, ln = [], [], []
        qoff, t = 0, a["ts"]
        for n_, op in _CIG.findall(tg["cg"]):
            n_ = int(n_)
            if op in "M=X":
                qb.append(qoff); tb.append(t); ln.append(n_); qoff += n_; t += n_
            elif op == "I":
                qoff += n_
            elif op in "DN":
                t += n_
        a["qb"], a["tb"], a["ln"] = np.array(qb), np.array(tb), np.array(ln)
        by_read[r].append(a)
    return by_read


def project(alns, qpos):
    """Reference positions of forward-read coordinate qpos under every alignment covering it: (chrom, tpos, strand, mapq, tp).
    On '-' alignments the CIGAR runs along the reference with the query reverse-complemented, so the query offset counts
    down from qe."""
    out = []
    for a in alns:
        if not (a["qs"] <= qpos < a["qe"]):
            continue
        off = (qpos - a["qs"]) if a["strand"] == "+" else (a["qe"] - 1 - qpos)
        j = np.searchsorted(a["qb"], off, side="right") - 1
        if j < 0:
            continue
        if off < a["qb"][j] + a["ln"][j]:
            out.append((a["chrom"], int(a["tb"][j] + off - a["qb"][j]), a["strand"], a["mapq"], a["tp"]))
        else:  # inside an insertion: take the next aligned base
            if j + 1 < len(a["qb"]):
                out.append((a["chrom"], int(a["tb"][j + 1]), a["strand"], a["mapq"], a["tp"]))
    return out


def cluster_loci(pts, tol=200):
    """Greedy clusters of (chrom, pos) within tol bp; returns list of member-index lists, largest first."""
    order = sorted(range(len(pts)), key=lambda i: (pts[i][0], pts[i][1]))
    cl, cur, last = [], [], None
    for i in order:
        c, x = pts[i]
        if last is not None and c == last[0] and x - last[1] <= tol:
            cur.append(i)
        else:
            if cur:
                cl.append(cur)
            cur = [i]
        last = (c, x)
    if cur:
        cl.append(cur)
    return sorted(cl, key=len, reverse=True)
