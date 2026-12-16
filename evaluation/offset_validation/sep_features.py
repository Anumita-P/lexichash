"""Feature-separation analysis (evaluation/PLAN_feature_separation.md with Amendments S1-S5).

  python3 sep_features.py --only {nctc,sim,ecoli,malaria} [--limit N]

A = node frequency (A_top, A_med), B = matched extent (B_cov, B_end), from LexicHash's own stored outputs. Truth, classes, pools,
clusters and C3 flags are Stage 2's (stage2_retrieval.py). Writes per-run rows; summarise_separation.py applies plan section 5.
"""
import argparse, collections, csv, gzip, os, sys
import numpy as np
from scipy.stats import rankdata

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
import ovlib as O  # noqa: E402
import d3_audit as A  # noqa: E402
import stage1_edges as S1  # noqa: E402
import stage2_retrieval as S2  # noqa: E402
from step1_noref import read_sketches, cells_for_mask, K  # noqa: E402

RES = A.RES
OUT = os.path.join(RES, "separation")
MINC = 10                       # S4: minimum keys of each class per stratum
AGREE_BINS = [(3, 4), (5, 8), (9, 16), (17, 10 ** 9)]
NM_BINS = [(1, 2), (3, 4), (5, 8), (9, 16), (17, 10 ** 9)]
FEATS = ("A_top", "A_med", "B_cov", "B_end")
SIGN = {"A_top": -1.0, "A_med": -1.0, "B_cov": 1.0, "B_end": -1.0}   # S1 orientation


def binof(x, bins):
    for i, (a, b) in enumerate(bins):
        if a <= x <= b:
            return i
    return -1


# ---------------------------------------------------------------------------------------------------------------- cells
def cells_ext(d, KO):
    """Per (key, mask) chosen cell exactly as ovlib.key_offsets, plus its mask, y, row and node size (feature A)."""
    S = read_sketches(os.path.join(d, "sketches.txt"))
    rows, H = S.shape
    n = rows // 2
    K_lo, K_hi, K_neg, K_m, K_p, K_y, K_ra = [], [], [], [], [], [], []
    for m in range(H):
        ia, ib, y = cells_for_mask(S[:, m])
        ok = (ia % n) != (ib % n)
        ia, ib, y = ia[ok], ib[ok], y[ok]
        ra_ = np.where(ia % n < ib % n, ia, ib)
        rb_ = np.where(ia % n < ib % n, ib, ia)
        neg = (ra_ >= n) != (rb_ >= n)
        K_lo.append(ra_ % n); K_hi.append(rb_ % n); K_neg.append(neg.astype(np.int8)); K_m.append(np.full(len(y), m, np.int16))
        K_p.append((ra_ >= n).astype(np.int8)); K_y.append(y); K_ra.append(ra_)
    lo = np.concatenate(K_lo).astype(np.int64); hi = np.concatenate(K_hi).astype(np.int64)
    neg = np.concatenate(K_neg); mk = np.concatenate(K_m).astype(np.int64); pr = np.concatenate(K_p)
    y = np.concatenate(K_y).astype(np.int64); ra = np.concatenate(K_ra).astype(np.int64)
    key = (lo * n + hi) * 2 + neg
    uk, inv = np.unique(key, return_inverse=True)
    km = inv * H + mk
    order = np.lexsort((pr, -y, km))
    first = np.r_[True, km[order][1:] != km[order][:-1]]
    sel = order[first]
    c_inv, c_m, c_y, c_ra = inv[sel], mk[sel], y[sel], ra[sel]
    assert (uk == KO["uk"]).all() and (c_inv == KO["c_inv"]).all(), "cells differ from ovlib.key_offsets"
    node = np.zeros(len(c_inv), np.int64)
    for m in range(H):
        ix = np.flatnonzero(c_m == m)
        if not len(ix):
            continue
        srt = np.sort(S[:, m])
        v = S[c_ra[ix], m]
        sh = (2 * (K - c_y[ix])).astype(np.uint64)
        lo_v = (v >> sh) << sh
        hi_v = lo_v | ((np.uint64(1) << sh) - np.uint64(1))
        node[ix] = np.searchsorted(srt, hi_v, "right") - np.searchsorted(srt, lo_v, "left")
    assert (node >= 2).all()
    return dict(c_m=c_m, c_y=c_y, node=node, n=n)


def key_A(KO, CE):
    nk = len(KO["uk"]); ci = KO["c_inv"]
    maxy = np.zeros(nk, np.int64); np.maximum.at(maxy, ci, CE["c_y"])
    at = CE["c_y"] == maxy[ci]
    big = np.iinfo(np.int64).max
    a_top = np.full(nk, big, np.int64); np.minimum.at(a_top, ci[at], CE["node"][at])
    ln = np.log(CE["node"].astype(float))
    o = np.lexsort((ln, ci))
    cnt = np.bincount(ci, minlength=nk); st = np.r_[0, np.cumsum(cnt)[:-1]]
    s_ln = ln[o]
    lo_i = st + (cnt - 1) // 2; hi_i = st + cnt // 2
    a_med = 0.5 * (s_ln[lo_i] + s_ln[hi_i])
    # cell behind A_top (first such cell in cell order), for copy number
    cand = np.flatnonzero(at & (CE["node"] == a_top[ci]))
    top_cell = np.full(nk, -1, np.int64)
    top_cell[ci[cand[::-1]]] = cand[::-1]
    return maxy, a_top, a_med, top_cell


# --------------------------------------------------------------------------------------------------------- B and flags
def key_BC(k, KO, C, ck_s, ck_e, L):
    """Median-chosen cluster (Stage 2 rule), C3 shape flags and S2 geometry for key index k."""
    st, nm = C["st"][k], KO["nm_key"][k]
    vals = C["bb"][st:st + nm]; idx = C["order"][st:st + nm]
    cs = list(range(ck_s[k], ck_e[k]))
    largest = max(C["csize"][c] for c in cs)
    nomaj = largest <= nm / 2
    amb = C["n_cl2"][k] >= 2
    m = np.median(vals)
    inside = [c for c in cs if C["cmin"][c] <= m <= C["cmax"][c]]
    ch = inside[0] if inside else min(cs, key=lambda c: min(abs(C["cmin"][c] - m), abs(C["cmax"][c] - m)))
    inc = (vals >= C["cmin"][ch]) & (vals <= C["cmax"][ch])
    cells = idx[inc]
    n_agree = len(cells)
    lo_r, hi_r, neg = int(KO["lo_k"][k]), int(KO["hi_k"][k]), int(KO["neg_k"][k])
    Llo, Lhi = float(L[lo_r]), float(L[hi_r])
    off = float(C["cmed"][ch])
    if neg == 0:
        dd = ((Llo - Lhi) - off) / 2
        I0, I1 = max(0.0, dd), min(Llo, Lhi + dd)
    else:
        D = (off + Llo + Lhi - 2) / 2
        I0, I1 = max(0.0, D - Lhi + 1), min(Llo, D + 1)
    OL = I1 - I0
    res = dict(amb=amb, nomaj=nomaj, largest_share=largest / nm, n_agree=n_agree, B_cov=np.nan, B_end=np.nan,
               B_reason="", dropped=0)
    if n_agree < 3:
        res["B_reason"] = "lt3"; return res
    if OL <= 0:
        res["B_reason"] = "noI"; return res
    s = KO["x_lo"][cells].astype(float); e = s + KO["cy"][cells].astype(float)
    cs_, ce_ = np.maximum(s, I0), np.minimum(e, I1)
    keep = ce_ > cs_
    res["dropped"] = int((~keep).sum())
    if not keep.any():
        res["B_cov"], res["B_end"] = 0.0, 1.0
        return res
    a0, a1 = cs_[keep].min(), ce_[keep].max()
    res["B_cov"] = (a1 - a0) / OL
    res["B_end"] = max(a0 - I0, I1 - a1) / OL
    return res


# ------------------------------------------------------------------------------------------------------------ statistics
def auc_two(t, f):
    r = rankdata(np.r_[t, f])
    return (r[:len(t)].sum() - len(t) * (len(t) + 1) / 2) / (len(t) * len(f))


def strat_auc(score, y, strata, tag, sink):
    """Pooled within-stratum AUC (S4). y: 1 true, 0 false. Returns (auc, share of false keys in estimable strata)."""
    groups = collections.defaultdict(list)
    for i, s in enumerate(strata):
        groups[s].append(i)
    num = den = 0.0; fe = 0; ftot = int((y == 0).sum())
    for s, ix in groups.items():
        ix = np.array(ix)
        t, f = score[ix][y[ix] == 1], score[ix][y[ix] == 0]
        est = len(t) >= MINC and len(f) >= MINC
        a = auc_two(t, f) if est else np.nan
        if sink is not None:
            sink.append(dict(tag, stratum="|".join(map(str, s)), n_true=len(t), n_false=len(f), estimable=est, auc=a))
        if est:
            w = len(t) * len(f); num += w * a; den += w; fe += len(f)
    share = fe / ftot if ftot else np.nan
    if den == 0 or share < 0.5:
        return np.nan, share
    return num / den, share


def reject(score, y, strata):
    """S4 retrieval metric on estimable strata: false-key-weighted rejection below the true 10th percentile."""
    groups = collections.defaultdict(list)
    for i, s in enumerate(strata):
        groups[s].append(i)
    rf = ft = rt = tt = 0
    for s, ix in groups.items():
        ix = np.array(ix)
        t, f = score[ix][y[ix] == 1], score[ix][y[ix] == 0]
        if len(t) < MINC or len(f) < MINC:
            continue
        thr = np.percentile(t, 10)
        rf += int((f < thr).sum()); ft += len(f); rt += int((t < thr).sum()); tt += len(t)
    return (rf / ft if ft else np.nan), (rt / tt if tt else np.nan), ft


def cv_delta(base, extra, y, lo, hi, n_reads, seed):
    """S5: read-disjoint 5-fold CV, identical folds; returns (auc_base, auc_aug, n_test_true, n_test_false)."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import roc_auc_score
    from sklearn.preprocessing import StandardScaler
    rng = np.random.default_rng(20261216 + seed)
    fold = rng.integers(0, 5, n_reads)
    fl, fh = fold[lo], fold[hi]
    pb, pa, yt = [], [], []
    for f_ in range(5):
        te = (fl == f_) & (fh == f_)
        tr = (fl != f_) & (fh != f_)
        if te.sum() == 0 or len(np.unique(y[tr])) < 2:
            continue
        for X, out in ((base, pb), (np.c_[base, extra], pa)):
            sc = StandardScaler().fit(X[tr])
            m = LogisticRegression(C=1.0, solver="lbfgs", max_iter=2000).fit(sc.transform(X[tr]), y[tr])
            out.append(m.predict_proba(sc.transform(X[te]))[:, 1])
        yt.append(y[te])
    if not yt:
        return np.nan, np.nan, 0, 0
    yt = np.concatenate(yt)
    nt, nf = int((yt == 1).sum()), int((yt == 0).sum())
    if nt < MINC or nf < MINC:
        return np.nan, np.nan, nt, nf
    return roc_auc_score(yt, np.concatenate(pb)), roc_auc_score(yt, np.concatenate(pa)), nt, nf


# ---------------------------------------------------------------------------------------------------------- copy number
def read_fasta(fn):
    op = gzip.open if fn.endswith(".gz") else open
    seqs, cur = [], []
    with op(fn, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur or seqs:
                    seqs.append("".join(cur))
                cur = []
            else:
                cur.append(line.strip())
    seqs.append("".join(cur))
    return seqs


_ENC = np.full(256, -1, np.int64)
for _c, _v in zip(b"ACGTacgt", (0, 1, 2, 3, 0, 1, 2, 3)):
    _ENC[_c] = _v


def kmer_index(ref_seqs, y):
    out = []
    for s in ref_seqs:
        c = _ENC[np.frombuffer(s.encode(), np.uint8)]
        if len(c) < y:
            continue
        bad = (c < 0).astype(np.int64)
        nb = np.convolve(bad, np.ones(y, np.int64), "valid") > 0
        c = np.where(c < 0, 0, c).astype(np.uint64)
        code = np.zeros(len(c) - y + 1, np.uint64)
        for j in range(y):
            code = (code << np.uint64(2)) | c[j:len(c) - y + 1 + j]
        out.append(code[~nb])
    return np.sort(np.concatenate(out)) if out else np.zeros(0, np.uint64)


def enc(s):
    v = 0
    for ch in s:
        x = "ACGT".find(ch)
        if x < 0:
            return None
        v = (v << 2) | x
    return v


def rc(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


# ---------------------------------------------------------------------------------------------------------------- per run
def analyse(run, strata_sink):
    label, cohort, kind, src, fa, d, s = run
    L, P, KO, C = A.load(run)
    KO["cy"] = None
    CE = cells_ext(d, KO)
    KO["cy"] = CE["c_y"]
    U = O.unique_reads(P)
    T = S2.true_pairs(P, U, L)
    pool = S2.read_keys(os.path.join(d, "pairwise_results.txt"))
    big = S2.read_keys(os.path.join(S2.RANK20, label, "s%d" % s, "pairwise_results.txt"))
    c_cut = min(k[3] for k in pool)
    kt = S2.key_table(label, s)
    n = KO["n"]
    kidx = {int(u): i for i, u in enumerate(KO["uk"])}
    ck_s = np.searchsorted(C["ckey"], np.arange(len(KO["uk"])), side="left")
    ck_e = np.searchsorted(C["ckey"], np.arange(len(KO["uk"])), side="right")
    maxy, a_top, a_med, top_cell = key_A(KO, CE)

    pool_set = {k[:3] for k in pool}
    pops = {"P1": [k for k in pool], "P2": [k for k in big if k[:3] not in pool_set]}
    rows = []
    checks = dict(maxy_mismatch=0, ncl2_mismatch=0, missing=0)
    cache = {}
    for pop, keys in pops.items():
        recs = []
        for k in keys:
            u = (k[0] * n + k[1]) * 2 + k[2]
            i = kidx.get(u)
            if i is None:
                checks["missing"] += 1; continue
            if maxy[i] != k[3]:
                checks["maxy_mismatch"] += 1
            tr = kt[k[:3]]
            if tr[3] != C["n_cl2"][i]:
                checks["ncl2_mismatch"] += 1
            if i not in cache:
                cache[i] = key_BC(i, KO, C, ck_s, ck_e, L)
            b = cache[i]
            recs.append(dict(i=i, lo=k[0], hi=k[1], maxy=int(maxy[i]), nm=int(KO["nm_key"][i]), A_top=float(a_top[i]),
                             A_med=float(a_med[i]), pad=tr[2] < c_cut, **b))
        for th in S2.THRESH:
            cls = [S2.pair_class((r["lo"], r["hi"]), U, T[th]) for r in recs]
            J = [r for r, c in zip(recs, cls) if c != "unjudged"]
            y = np.array([1 if c == "true" else 0 for c in cls if c != "unjudged"])
            R = dict(cohort=cohort, set=label, seed=s, pop=pop, threshold=th, keys=len(recs),
                     unjudged=len(recs) - len(J), n_true=int((y == 1).sum()), n_false=int((y == 0).sum()), cutoff=c_cut, **checks)
            if len(J) == 0:
                rows.append(R); continue
            mx = np.array([r["maxy"] for r in J]); nmb = np.array([binof(r["nm"], NM_BINS) for r in J])
            ag = np.array([r["n_agree"] for r in J]); agb = np.array([binof(x, AGREE_BINS) for x in ag])
            combo = np.array([4 * r["amb"] + 2 * r["nomaj"] + r["pad"] for r in J])
            Bdef = np.array([not np.isnan(r["B_cov"]) for r in J])
            # undefined-B counts per agreeing count and matching-mask stratum
            for cl, yy in (("true", 1), ("false", 0)):
                R["B_undef_%s" % cl] = int(((~Bdef) & (y == yy)).sum())
                R["B_undef_%s_lt3" % cl] = int(np.array([r["B_reason"] == "lt3" for r in J])[y == yy].sum())
                R["B_undef_%s_noI" % cl] = int(np.array([r["B_reason"] == "noI" for r in J])[y == yy].sum())
                for bi, (a_, b_) in enumerate(NM_BINS):
                    R["B_undef_%s_nm%d" % (cl, bi)] = int(((~Bdef) & (y == yy) & (nmb == bi)).sum())
            R["B_blocks_dropped"] = int(sum(r["dropped"] for r in J))
            for ft in FEATS:
                sc = SIGN[ft] * np.array([r[ft] for r in J], float)
                isB = ft.startswith("B")
                sel = Bdef if isB else np.ones(len(J), bool)
                q1 = [(mx[j], agb[j]) if isB else (mx[j],) for j in range(len(J))]
                q2 = [q1[j] + (combo[j], nmb[j]) for j in range(len(J))]
                sub = np.flatnonzero(sel)
                tag = dict(cohort=cohort, set=label, seed=s, pop=pop, threshold=th, feature=ft)
                sink1 = strata_sink if (pop == "P1" and th == "theta02") else None
                R["%s_q1_auc" % ft], R["%s_q1_share" % ft] = strat_auc(sc[sub], y[sub], [q1[j] for j in sub], dict(tag, q="Q1"), sink1)
                R["%s_q2_auc" % ft], R["%s_q2_share" % ft] = strat_auc(sc[sub], y[sub], [q2[j] for j in sub], dict(tag, q="Q2"), sink1)
                R["%s_reject" % ft], R["%s_true_loss" % ft], R["%s_reject_nfalse" % ft] = reject(sc[sub], y[sub], [q1[j] for j in sub])
                R["%s_n_true" % ft], R["%s_n_false" % ft] = int((y[sub] == 1).sum()), int((y[sub] == 0).sum())
            # S5 cross-validation
            base = np.array([[r["maxy"], np.log2(r["nm"]), C["n_cl2"][r["i"]], r["largest_share"], r["nomaj"], r["pad"]] for r in J], float)
            lo_a = np.array([r["lo"] for r in J]); hi_a = np.array([r["hi"] for r in J])
            exA = np.array([[np.log(r["A_top"]), r["A_med"]] for r in J])
            ab, aa, nt, nf = cv_delta(base, exA, y, lo_a, hi_a, n, s)
            R.update(cv_A_base=ab, cv_A_aug=aa, cv_A_delta=aa - ab, cv_A_test_true=nt, cv_A_test_false=nf)
            sb = np.flatnonzero(Bdef)
            if len(sb):
                exB = np.array([[J[j]["B_cov"], J[j]["B_end"]] for j in sb])
                bb_, ba_, nt, nf = cv_delta(base[sb], exB, y[sb], lo_a[sb], hi_a[sb], n, s)
            else:
                bb_ = ba_ = np.nan; nt = nf = 0
            R.update(cv_B_base=bb_, cv_B_aug=ba_, cv_B_delta=ba_ - bb_, cv_B_test_true=nt, cv_B_test_false=nf)
            if th == "theta02":
                # descriptive: false-key kinds
                ov = np.array([(r["lo"], r["hi"]) in T["o0"] for r in J])
                for kind_, msk in (("nonov", (y == 1) | ((y == 0) & ~ov)), ("ovlow", (y == 1) | ((y == 0) & ov))):
                    for ft in FEATS:
                        isB = ft.startswith("B")
                        sc = SIGN[ft] * np.array([r[ft] for r in J], float)
                        sub = np.flatnonzero(msk & (Bdef if isB else True))
                        q1 = [(mx[j], agb[j]) if isB else (mx[j],) for j in sub]
                        R["%s_q1_auc_%s" % (ft, kind_)], _ = strat_auc(sc[sub], y[sub], q1, {}, None)
                R["n_false_nonov"] = int(((y == 0) & ~ov).sum()); R["n_false_ovlow"] = int(((y == 0) & ov).sum())
                # descriptive: B_cov of true keys by agreeing bin
                bc = np.array([r["B_cov"] for r in J])
                for bi in range(len(AGREE_BINS)):
                    v = bc[(y == 1) & Bdef & (agb == bi)]
                    for q in (10, 50, 90):
                        R["Bcov_true_ag%d_p%d" % (bi, q)] = float(np.percentile(v, q)) if len(v) else np.nan
                    R["Bcov_true_ag%d_n" % bi] = len(v)
                    v = bc[(y == 0) & Bdef & (agb == bi)]
                    R["Bcov_false_ag%d_p50" % bi] = float(np.percentile(v, 50)) if len(v) else np.nan
                if cohort == "nctc" and pop == "P1":
                    R.update(copy_number(run, J, y, ov, KO, CE, top_cell, mx))
            rows.append(R)
    return rows


def copy_number(run, J, y, ov, KO, CE, top_cell, mx):
    label, *_ = run
    out = {}
    fz = [j for j in range(len(J)) if y[j] == 0 and not ov[j]]
    hiy = [j for j in fz if J[j]["maxy"] >= 20]
    out["cn_nonov_false"] = len(fz); out["cn_maxy_lt20"] = len(fz) - len(hiy)
    if not hiy:
        return out
    reads = read_fasta(run[4])
    ref = read_fasta(os.path.join(A.OV, "step2", "assemblies", label + ".fna.gz"))
    ref = [r.upper() for r in ref]
    need = collections.defaultdict(list)
    for j in hiy:
        cell = top_cell[J[j]["i"]]
        yy = int(CE["c_y"][cell]); st = int(KO["x_lo"][cell])
        sq = reads[J[j]["lo"]][st:st + yy].upper()
        need[yy].append((j, sq))
    cnt = {}
    for yy, lst in need.items():
        idx = kmer_index(ref, yy)
        for j, sq in lst:
            a, b = enc(sq), enc(rc(sq))
            if a is None or len(sq) != yy:
                cnt[j] = -1; continue
            c = 0
            for v in {a, b} if a != b else {a}:
                v = np.uint64(v)
                c += int(np.searchsorted(idx, v, "right") - np.searchsorted(idx, v, "left"))
            cnt[j] = c
    cls = {j: ("bad" if c < 0 else "c0" if c == 0 else "c1" if c == 1 else "c2" if c == 2 else "c3") for j, c in cnt.items()}
    for c_ in ("bad", "c0", "c1", "c2", "c3"):
        out["cn_%s" % c_] = sum(v == c_ for v in cls.values())
    sc = -np.array([r["A_top"] for r in J], float)
    for c_ in ("c2", "c3"):
        sub = [j for j in range(len(J)) if y[j] == 1 or cls.get(j) == c_]
        sub = np.array(sub)
        out["A_top_q1_auc_%s" % c_], _ = strat_auc(sc[sub], y[sub], [(mx[j],) for j in sub], {}, None)
    return out


def main(a):
    os.makedirs(OUT, exist_ok=True)
    rs = [r for r in S1.runs() if r[1] == a.only]
    if a.limit:
        rs = rs[:a.limit]
    rows, strata = [], []
    for r in rs:
        rows += analyse(r, strata)
        print(r[0], r[6], "done", flush=True)
    fn = os.path.join(OUT if a.limit else RES, "separation_%s%s.csv" % (a.only, "_test" if a.limit else ""))
    cols = []
    for r in rows:
        cols += [c for c in r if c not in cols]
    with open(fn, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols); w.writeheader(); w.writerows(rows)
    with gzip.open(os.path.join(OUT, "strata_%s%s.csv.gz" % (a.only, "_test" if a.limit else "")), "wt", newline="") as fh:
        w = csv.DictWriter(fh, list(strata[0].keys()) if strata else ["none"]); w.writeheader(); w.writerows(strata)
    print("wrote", fn)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", required=True, choices=["nctc", "sim", "ecoli", "malaria"])
    ap.add_argument("--limit", type=int, default=0)
    main(ap.parse_args())
