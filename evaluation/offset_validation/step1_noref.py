"""Offset validation, step 1 (no reference): padding P1-P3, within-pair clusters A1-A2, triangle closure D1.

Definitions: evaluation/PLAN_offset_validation.md, Sections 4.1-4.3, 4.5 and Addendum 1 (fixed before any run).

  python3 step1_noref.py run  --sjs <SJS repo> --bin <dir with lexichash, sketch_positions> --work <dir> --datasets ... --seeds 1 2 3
  python3 step1_noref.py analyse --sjs <SJS repo> --work <dir> --out <results dir> --datasets ... --seeds 1 2 3

`run` calls the C++ program of branch sketch-speed (pool and sketches) and sketch_positions (picks, values, read lengths).
`analyse` writes one summary row per (data set, seed) and per gap g, plus per-key and per-triangle tables (gzip CSV).
"""
import argparse, gzip, json, os, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import lh_eval as E  # noqa: E402
import multi_dataset_eval as M  # noqa: E402

K, MINK, ALPHA, NHASH = 32, 14, 5, 500
GAPS = [500, 100, 2000]  # primary first (Section 4.3)
TRI_CAP = 2_000_000


# ------------------------------------------------------------------------------------------------ run
def run(a):
    for ds in a.datasets:
        fa = os.path.join(a.sjs, "filtered_fasta", ds + "_reads.fasta")
        for s in a.seeds:
            d = os.path.join(a.work, ds, "s%d" % s)
            if os.path.exists(os.path.join(d, "done")):
                continue
            os.makedirs(d, exist_ok=True)
            mf = os.path.join(d, "masks.txt")
            if os.path.exists(mf):
                os.remove(mf)  # the program saves the masks of --seed only when the file does not exist
            cmd = [os.path.join(a.bin, "lexichash"), "--out", d, "--fasta", fa, "--n_hash", str(NHASH), "--alpha", str(ALPHA),
                   "--n_cpu", "2", "--max_k", str(K), "--min_k", str(MINK), "--seed", str(s), "--mask_file", mf, "--sketch_impl", "sa"]
            r = subprocess.run(cmd, capture_output=True, text=True)
            if r.returncode != 0:
                raise RuntimeError(ds + " lexichash failed: " + r.stderr[-300:])
            r = subprocess.run([os.path.join(a.bin, "sketch_positions"), fa, mf, "1", d], capture_output=True, text=True)
            if r.returncode != 0:
                raise RuntimeError(ds + " sketch_positions failed: " + r.stderr[-300:])
            open(os.path.join(d, "done"), "w").close()
            print(ds, s, "done", flush=True)


# ------------------------------------------------------------------------------------------------ helpers
def read_sketches(path):
    rows = []
    with open(path) as fh:
        for line in fh:
            rows.append(np.array(line.split(":", 1)[1].split(), dtype=np.uint64))
    return np.vstack(rows)


def read_pool(path):
    out = []
    with open(path) as fh:
        for line in fh:
            p = line.split()
            if len(p) >= 4:
                a, b = int(p[0]) - 1, int(p[1]) - 1
                out.append((min(a, b), max(a, b), 1 if p[3] == "-" else 0))
    return out


def plen(x):
    y = np.zeros(x.shape, np.int16)
    for k in range(32):
        y += ((x >> np.uint64(62 - 2 * k)) == 0)
    return y


def cells_for_mask(v):
    """All row pairs (i < j) sharing >= MINK leading bases in value vector v, with their y."""
    pre = v >> np.uint64(2 * (K - MINK))
    order = np.argsort(pre, kind="stable")
    ps = pre[order]
    starts = np.flatnonzero(np.r_[True, ps[1:] != ps[:-1]])
    sizes = np.diff(np.r_[starts, len(ps)])
    A, B = [], []
    for s in np.unique(sizes[sizes >= 2]):
        st = starts[sizes == s]
        iu, ju = np.triu_indices(s, 1)
        A.append((st[:, None] + iu[None, :]).ravel())
        B.append((st[:, None] + ju[None, :]).ravel())
    if not A:
        return np.zeros(0, np.int64), np.zeros(0, np.int64), np.zeros(0, np.int16)
    ia, ib = order[np.concatenate(A)], order[np.concatenate(B)]
    return ia, ib, plen(v[ia] ^ v[ib])


def n50(L):
    s = np.sort(L)[::-1]
    c = np.cumsum(s)
    return int(s[np.searchsorted(c, c[-1] / 2)])


# ------------------------------------------------------------------------------------------------ analyse one run
def analyse_one(ds, seed, d, true_pairs, gc):
    S = read_sketches(os.path.join(d, "sketches.txt"))
    rows, H = S.shape
    n = rows // 2
    POS = np.fromfile(os.path.join(d, "pos.bin"), np.int32).reshape(rows, H)
    VAL = np.fromfile(os.path.join(d, "val.bin"), np.uint64).reshape(rows, H)
    L = np.fromfile(os.path.join(d, "len.bin"), np.int32).astype(np.int64)
    assert len(L) == n
    value_mismatch = int((VAL != S).sum())
    LR = np.r_[L, L]
    T = LR[:, None] - POS  # real bases from each pick
    pool = read_pool(os.path.join(d, "pairwise_results.txt"))

    # ---- cells: (key, mask, pairing) -> y
    K_lo, K_hi, K_neg, K_m, K_p, K_y, K_ra, K_rb = [], [], [], [], [], [], [], []
    for m in range(H):
        ia, ib, y = cells_for_mask(S[:, m])
        ok = (ia % n) != (ib % n)
        ia, ib, y = ia[ok], ib[ok], y[ok]
        ra_ = np.where(ia % n < ib % n, ia, ib)  # row of the lower read
        rb_ = np.where(ia % n < ib % n, ib, ia)
        neg = (ra_ >= n) != (rb_ >= n)
        pairing = np.where(neg, (ra_ >= n).astype(np.int8), (ra_ >= n).astype(np.int8))  # 0 = lower read's forward row
        K_lo.append(ra_ % n); K_hi.append(rb_ % n); K_neg.append(neg.astype(np.int8)); K_m.append(np.full(len(y), m, np.int16))
        K_p.append(pairing); K_y.append(y); K_ra.append(ra_); K_rb.append(rb_)
    lo = np.concatenate(K_lo).astype(np.int64); hi = np.concatenate(K_hi).astype(np.int64)
    neg = np.concatenate(K_neg); mk = np.concatenate(K_m).astype(np.int64); pr = np.concatenate(K_p)
    y = np.concatenate(K_y).astype(np.int64); ra = np.concatenate(K_ra).astype(np.int64); rb = np.concatenate(K_rb).astype(np.int64)
    key = (lo * n + hi) * 2 + neg
    yr = np.minimum(y, np.minimum(T[ra, mk], T[rb, mk]))

    # per key MAXY (hash) and MAXY over real bases
    uk, inv = np.unique(key, return_inverse=True)
    maxy = np.zeros(len(uk), np.int64); np.maximum.at(maxy, inv, y)
    maxyr = np.zeros(len(uk), np.int64); np.maximum.at(maxyr, inv, yr)
    keep = maxy >= MINK
    pool_keys = np.array([(a * n + b) * 2 + g for a, b, g in pool], np.int64)
    in_pool = np.isin(uk, pool_keys)
    pool_missing = int((~np.isin(pool_keys, uk)).sum())

    # ---- choose one pairing per (key, mask): larger y; tie -> pairing 0 (lower read's forward row)
    km = inv * H + mk
    order = np.lexsort((pr, -y, km))
    first = np.r_[True, km[order][1:] != km[order][:-1]]
    sel = order[first]
    c_key, c_inv, c_m, c_y = key[sel], inv[sel], mk[sel], y[sel]
    c_ra, c_rb, c_neg, c_lo, c_hi = ra[sel], rb[sel], neg[sel], lo[sel], hi[sel]
    pa, pb = POS[c_ra, c_m].astype(np.int64), POS[c_rb, c_m].astype(np.int64)
    Llo, Lhi = L[c_lo], L[c_hi]
    s_lo = np.where(c_ra < n, pa, Llo - pa - c_y)
    s_hi = np.where(c_rb < n, pb, Lhi - pb - c_y)
    d_plus = s_lo - s_hi
    D_minus = s_lo + s_hi + c_y - 1  # exact anti-diagonal invariant (code's d minus 1)
    b2 = np.where(c_neg == 1, 2 * D_minus - (Llo + Lhi) + 2, (Llo - Lhi) - 2 * d_plus)  # 2 x midpoint offset b

    # ---- P1-P3
    P = dict(dataset=ds, seed=seed, n_reads=n, mean_len=float(L.mean()), n50=n50(L), gc=gc,
             value_mismatch=value_mismatch, pool_size=len(pool), pool_keys_not_found=pool_missing,
             P1_picks_padded=float((T < K).mean()),
             keys_all=int(keep.sum()), keys_pool=int((keep & in_pool).sum()))
    infl = maxy != maxyr
    P["P2_share_keys_all_inflated"] = float(infl[keep].mean())
    P["P2_share_keys_pool_inflated"] = float(infl[keep & in_pool].mean()) if (keep & in_pool).any() else np.nan
    P["P2_mean_inflation_bases_inflated_keys"] = float((maxy - maxyr)[keep & infl].mean()) if (keep & infl).any() else 0.0
    N = ALPHA * n
    srt = np.sort(maxy[keep])[::-1]
    c = int(srt[min(N, len(srt)) - 1])
    P["P3_cutoff_c"] = c
    P["P3_keys_tied_at_c"] = int((maxy[keep] == c).sum())
    P["P3_keys_ge_c_real_below_c"] = int(((maxy >= c) & (maxyr < c) & keep).sum())
    P["P3_pool_keys_real_below_c"] = int(((maxyr < c) & in_pool & keep).sum())

    # ---- per key, per gap: clusters
    rows_out, key_tables, tri_tables = [], [], []
    nm_key = np.bincount(c_inv, minlength=len(uk))
    for g in GAPS:
        o = np.lexsort((b2, c_inv))
        ki, bb = c_inv[o], b2[o]
        newc = np.r_[True, (ki[1:] != ki[:-1]) | (np.diff(bb) > 2 * g)]
        cid = np.cumsum(newc) - 1
        csize = np.bincount(cid)
        cmin = bb[newc]
        last = np.r_[np.flatnonzero(newc)[1:] - 1, len(bb) - 1]
        cmax = bb[last]
        cspan = (cmax - cmin) / 2.0
        ckey = ki[newc]
        n_cl = np.bincount(ckey, minlength=len(uk))
        n_cl2 = np.bincount(ckey[csize >= 2], minlength=len(uk))
        n_single = np.bincount(ckey[csize == 1], minlength=len(uk))
        # median representative of single-cluster keys
        rep = np.full(len(uk), np.nan)
        span1 = np.full(len(uk), np.nan)
        single = (n_cl == 1) & (nm_key >= 2)
        st = np.r_[0, np.cumsum(nm_key)[:-1]]
        for kk in np.flatnonzero(single & in_pool):
            vals = bb[st[kk]:st[kk] + nm_key[kk]]
            rep[kk] = np.median(vals) / 2.0
            span1[kk] = (vals[-1] - vals[0]) / 2.0
        lo_k = (uk // 2) // n; hi_k = (uk // 2) % n; neg_k = uk % 2
        truth = np.array([(int(a_), int(b_)) in true_pairs for a_, b_ in zip(lo_k, hi_k)])
        amb = n_cl2 >= 2
        R = dict(P)
        R["gap"] = g
        for popname, mask_ in (("pool", keep & in_pool & (nm_key >= 2)), ("all2", keep & (nm_key >= 2))):
            sz = csize[(csize >= 2) & mask_[ckey]]
            sp = cspan[(csize >= 2) & mask_[ckey]]
            R["A_%s_keys" % popname] = int(mask_.sum())
            R["A2_%s_share_ambiguous" % popname] = float(amb[mask_].mean()) if mask_.any() else np.nan
            R["A2_%s_share_ambiguous_true" % popname] = float(amb[mask_ & truth].mean()) if (mask_ & truth).any() else np.nan
            R["A2_%s_share_ambiguous_false" % popname] = float(amb[mask_ & ~truth].mean()) if (mask_ & ~truth).any() else np.nan
            R["A1_%s_mean_clusters_ge2" % popname] = float(n_cl2[mask_].mean()) if mask_.any() else np.nan
            R["A1_%s_mean_singletons" % popname] = float(n_single[mask_].mean()) if mask_.any() else np.nan
            R["A1_%s_cluster_size_median" % popname] = float(np.median(sz)) if len(sz) else np.nan
            R["A1_%s_cluster_span_median_bp" % popname] = float(np.median(sp)) if len(sp) else np.nan
            R["A1_%s_cluster_span_p90_bp" % popname] = float(np.percentile(sp, 90)) if len(sp) else np.nan
            R["A1_%s_cluster_span_max_bp" % popname] = float(sp.max()) if len(sp) else np.nan
        R["A_pool_keys_one_mask"] = int((keep & in_pool & (nm_key == 1)).sum())
        # ---- D1 triangles on single-cluster pool edges
        pk = keep & in_pool
        both = {}
        for kk in np.flatnonzero(pk):
            both.setdefault((lo_k[kk], hi_k[kk]), []).append(kk)
        two_strand = {p_ for p_, v in both.items() if len(v) > 1}
        R["D1_pool_pairs_both_strands"] = len(two_strand)
        edge = {}
        for kk in np.flatnonzero(pk & single):
            p_ = (int(lo_k[kk]), int(hi_k[kk]))
            if p_ in two_strand:
                continue
            edge[p_] = (-1 if neg_k[kk] else 1, rep[kk], span1[kk], bool(truth[kk]))
        R["D1_single_cluster_edges"] = len(edge)
        adj = {}
        for (x, y_) in edge:
            adj.setdefault(x, set()).add(y_); adj.setdefault(y_, set()).add(x)
        tris = []
        for (x, y_) in edge:
            for z in adj[x] & adj[y_]:
                if z > y_:
                    tris.append((x, y_, z))
        R["D1_triangles"] = len(tris)
        sampled = False
        if len(tris) > TRI_CAP:
            rng = np.random.default_rng(1)
            tris = [tris[i] for i in rng.choice(len(tris), TRI_CAP, replace=False)]
            sampled = True
        R["D1_sampled"] = sampled
        if tris:
            e1 = [edge[(x, y_)] for x, y_, z in tris]; e2 = [edge[(y_, z)] for x, y_, z in tris]; e3 = [edge[(x, z)] for x, y_, z in tris]
            a1, b1 = np.array([e[0] for e in e1]), np.array([e[1] for e in e1])
            a2, b2_ = np.array([e[0] for e in e2]), np.array([e[1] for e in e2])
            a3, b3 = np.array([e[0] for e in e3]), np.array([e[1] for e in e3])
            par = (a1 * a2) == a3
            disc = np.abs(a2 * b1 + b2_ - b3)
            ntrue = np.array([e1[i][3] + e2[i][3] + e3[i][3] for i in range(len(tris))])
            spans = np.array([e1[i][2] + e2[i][2] + e3[i][2] for i in range(len(tris))])
            R["D1_parity_fail_share"] = float((~par).mean())
            for lab, sel_ in (("all", np.ones(len(tris), bool)), ("3true", ntrue == 3), ("lt3true", ntrue < 3)):
                q = par & sel_
                R["D1_%s_n" % lab] = int(sel_.sum())
                R["D1_%s_parity_fail" % lab] = int((~par & sel_).sum())
                for qq in (50, 90, 99):
                    R["D1_%s_disc_p%d_bp" % (lab, qq)] = float(np.percentile(disc[q], qq)) if q.any() else np.nan
                R["D1_%s_share_disc_gt_g" % lab] = float((disc[q] > g).mean()) if q.any() else np.nan
            tri_tables.append(dict(x=[t[0] for t in tris], y=[t[1] for t in tris], z=[t[2] for t in tris], parity_ok=par.astype(int),
                                   disc_bp=disc, edges_true=ntrue, span_sum_bp=spans, gap=np.full(len(tris), g)))
        rows_out.append(R)
        key_tables.append(dict(lo=lo_k[keep], hi=hi_k[keep], neg=neg_k[keep], in_pool=in_pool[keep].astype(int),
                               true=truth[keep].astype(int), n_masks=nm_key[keep], maxy=maxy[keep], maxy_real=maxyr[keep],
                               n_clusters=n_cl[keep], n_clusters_ge2=n_cl2[keep], n_singletons=n_single[keep],
                               rep_offset_bp=rep[keep], single_span_bp=span1[keep], gap=np.full(int(keep.sum()), g)))
    return rows_out, key_tables, tri_tables


def write_gz(path, tables):
    cols = list(tables[0].keys())
    with gzip.open(path, "wt") as fh:
        fh.write(",".join(cols) + "\n")
        for t in tables:
            arrs = [np.asarray(t[c_]) for c_ in cols]
            for i in range(len(arrs[0])):
                fh.write(",".join(str(a_[i]) for a_ in arrs) + "\n")


def analyse(a):
    import csv
    os.makedirs(a.out, exist_ok=True)
    summary = []
    for ds in a.datasets:
        fa = os.path.join(a.sjs, "filtered_fasta", ds + "_reads.fasta")
        _, _, gc = M.fasta_stats(fa)
        gt = os.path.join(a.work, ds, "gt.txt")
        if not os.path.exists(gt):
            M.convert_gt(os.path.join(a.sjs, "groundTruths", ds + "_daligner_ground_truth.txt"), gt)
        true_pairs = E.load_true_pairs(gt, E.read_lengths(fa))
        for s in a.seeds:
            d = os.path.join(a.work, ds, "s%d" % s)
            rows, keys, tris = analyse_one(ds, s, d, true_pairs, gc)
            summary.extend(rows)
            kd = os.path.join(a.out, "keys"); os.makedirs(kd, exist_ok=True)
            write_gz(os.path.join(kd, "%s_s%d.csv.gz" % (ds, s)), keys)
            if tris:
                td = os.path.join(a.out, "triangles"); os.makedirs(td, exist_ok=True)
                write_gz(os.path.join(td, "%s_s%d.csv.gz" % (ds, s)), tris)
            print(ds, s, "analysed", flush=True)
    cols = list(summary[0].keys())
    for r in summary:
        for c_ in r:
            if c_ not in cols:
                cols.append(c_)
    with open(os.path.join(a.out, "step1_per_dataset_seed_gap.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in summary:
            w.writerow(r)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "analyse"])
    ap.add_argument("--sjs", required=True)
    ap.add_argument("--bin")
    ap.add_argument("--work", required=True)
    ap.add_argument("--out")
    ap.add_argument("--datasets", nargs="+", required=True)
    ap.add_argument("--seeds", nargs="+", type=int, default=[1, 2, 3])
    a = ap.parse_args()
    run(a) if a.cmd == "run" else analyse(a)
