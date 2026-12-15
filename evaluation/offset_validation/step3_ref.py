"""Offset validation, steps 3-5: reference-based analysis (A3, A4 i, D2, D3, opposite strands, strata) for NCTC, the
error-free simulations, the E. coli sets and P. falciparum. Definitions: PLAN_offset_validation.md, Addenda 1-3.

Each analysed set needs a run directory with sketches.txt, pairwise_results.txt, pos.bin, val.bin, len.bin (step1_noref.py
`run`, or `run_generic` here) and placements (PAF, or a TSV of read intervals).
"""
import csv, gzip, json, os, random, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
import ovlib as O  # noqa: E402
from step1_noref import analyse_one, NHASH, ALPHA, K, MINK  # noqa: E402

GAPS = [500, 100, 2000]


def run_generic(binary_dir, fasta, d, seed):
    """Same commands as step1_noref.run, for any FASTA."""
    if os.path.exists(os.path.join(d, "done")):
        return
    os.makedirs(d, exist_ok=True)
    mf = os.path.join(d, "masks.txt")
    if os.path.exists(mf):
        os.remove(mf)
    cmd = [os.path.join(binary_dir, "lexichash"), "--out", d, "--fasta", fasta, "--n_hash", str(NHASH), "--alpha", str(ALPHA),
           "--n_cpu", "2", "--max_k", str(K), "--min_k", str(MINK), "--seed", str(seed), "--mask_file", mf, "--sketch_impl", "sa"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError("lexichash failed: " + r.stderr[-300:])
    r = subprocess.run([os.path.join(binary_dir, "sketch_positions"), fasta, mf, "1", d], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError("sketch_positions failed: " + r.stderr[-300:])
    open(os.path.join(d, "done"), "w").close()


def pct(x, q):
    return float(np.percentile(x, q)) if len(x) else np.nan


def opposite_strand_share(P, U):
    """Among pairs of uniquely placed reads whose placements overlap on one contig: share on opposite strands."""
    by = {}
    for q in U:
        ct, s, c2, ts, te = P[q][0][:5]
        by.setdefault(ct, []).append((ts, te, s))
    same = opp = 0
    for ct, iv in by.items():
        iv.sort()
        ends = []
        for ts, te, s in iv:
            active = [(e, s2) for e, s2 in ends if e > ts]
            for e, s2 in active:
                if s2 == s:
                    same += 1
                else:
                    opp += 1
            ends = active + [(te, s)]
    tot = same + opp
    return (opp / tot if tot else np.nan), tot


def rep_cell(KO, C, kk, c):
    """Cell of key kk in cluster c whose offset is closest to the cluster median (Addendum 4)."""
    st, nm = C["st"][kk], KO["nm_key"][kk]
    idx = C["order"][st:st + nm]
    vals = C["bb"][st:st + nm]
    inc = (vals >= C["cmin"][c]) & (vals <= C["cmax"][c])
    j = np.flatnonzero(inc)[np.argmin(np.abs(vals[inc] - C["cmed"][c]))]
    return int(idx[j])


def _stats(R, pre, arr, g):
    for q in (50, 90, 99):
        R["%s_p%d_bp" % (pre, q)] = pct(arr, q)
    R["%s_share_gt_g" % pre] = float((arr > g).mean()) if len(arr) else np.nan


def analyse_ref_run(label, seed, d, P, prim_ident):
    KO = O.key_offsets(d)
    n, L = KO["n"], KO["L"]
    U = O.unique_reads(P)
    has_cigar = any(pl[8] is not None for v in P.values() for pl in v)
    out = []
    pop = KO["in_pool"] & (KO["nm_key"] >= 2)
    pid = np.full(len(KO["uk"]), np.nan)
    for kk in np.flatnonzero(pop):
        lo, hi = int(KO["lo_k"][kk]), int(KO["hi_k"][kk])
        if lo in prim_ident and hi in prim_ident:
            pid[kk] = (prim_ident[lo] + prim_ident[hi]) / 2
    have = pop & ~np.isnan(pid)
    q75 = float(np.percentile(pid[have], 75)) if have.any() else np.nan
    u = lambda x, Lq: 2 * int(x) - (int(Lq) - 1)  # 2u
    for g in GAPS:
        C = O.clusters(KO, g)
        ck_start = np.searchsorted(C["ckey"], np.arange(len(KO["uk"])), side="left")
        ck_end = np.searchsorted(C["ckey"], np.arange(len(KO["uk"])), side="right")
        R = dict(set=label, seed=seed, gap=g, n_reads=n, reads_placed=len(P), reads_unique=len(U), has_cigar=has_cigar)
        # ---- A3 (anchored and cigar truth)
        acc = {}
        n_pop = {"unique": 0, "ambiguous": 0}
        for kk in np.flatnonzero(pop):
            lo, hi = int(KO["lo_k"][kk]), int(KO["hi_k"][kk])
            a = -1 if KO["neg_k"][kk] else 1
            stratum = "unique" if (lo in U and hi in U) else "ambiguous"
            n_pop[stratum] += 1
            vals = C["bb"][C["st"][kk]:C["st"][kk] + KO["nm_key"][kk]]
            m = np.median(vals)
            cs = list(range(ck_start[kk], ck_end[kk]))
            inside = [c for c in cs if C["cmin"][c] <= m <= C["cmax"][c]]
            ch = inside[0] if inside else min(cs, key=lambda c: min(abs(C["cmin"][c] - m), abs(C["cmax"][c] - m)))
            majority = max(C["csize"][c] for c in cs) > KO["nm_key"][kk] / 2
            amb = C["n_cl2"][kk] >= 2
            subs = ["all", "majority" if majority else "no_majority", "ambiguous_key" if amb else "single_cluster_key"]
            labels = O.truth_labels(P, L, lo, hi, require_overlap=True)
            res = {}
            if labels:
                res["anchor"] = (O.agrees(a, C["cmed"][ch], labels, g), any(O.agrees(a, C["cmed"][c], labels, g) for c in cs))
            if has_cigar:
                ok, okg = [], []
                for c in cs:
                    cell = rep_cell(KO, C, kk, c)
                    lab = O.local_truth(P, L, lo, hi, KO["x_lo"][cell])
                    ok.append(None if not lab else O.agrees(a, C["cmed"][c], lab, g))
                    okg.append(O.gpos_verdict(P, lo, hi, KO["x_lo"][cell], KO["x_hi"][cell], a, g))
                known = [v for v in ok if v is not None]
                if ok[cs.index(ch)] is not None:
                    res["cigar"] = (ok[cs.index(ch)], any(known))
                if okg[cs.index(ch)] is not None:
                    res["gpos"] = (okg[cs.index(ch)], any(v for v in okg if v is not None))
            for truth in ("anchor", "cigar", "gpos"):
                for sub in subs:
                    s_ = acc.setdefault((truth, stratum, sub), [0, 0, 0, 0])
                    s_[0] += 1
                    if truth in res:
                        s_[1] += 1; s_[2] += res[truth][0]; s_[3] += res[truth][1]
        for truth in ("anchor", "cigar", "gpos"):
            for st_ in ("unique", "ambiguous"):
                R["A3_%s_pool_keys" % st_] = n_pop[st_]
                for sub in ("all", "majority", "no_majority", "single_cluster_key", "ambiguous_key"):
                    v = acc.get((truth, st_, sub), [0, 0, 0, 0])
                    pre = "A3_%s_%s_%s" % (truth, st_, sub)
                    R[pre + "_keys"] = v[0]
                    R[pre + "_with_truth"] = v[1]
                    R[pre + "_chosen_correct"] = v[2] / v[1] if v[1] else np.nan
                    R[pre + "_any_correct"] = v[3] / v[1] if v[1] else np.nan
        # ---- A4 (i)
        ambk = C["n_cl2"] >= 2
        top = have & (pid >= q75)
        R["A4i_pair_identity_q75"] = q75
        R["A4i_A2_top_quartile"] = float(ambk[top].mean()) if top.any() else np.nan
        R["A4i_A2_other"] = float(ambk[have & ~top].mean()) if (have & ~top).any() else np.nan
        R["A4i_n_top"] = int(top.sum())
        # ---- D2
        edge, two = O.single_cluster_edges(KO, C)
        tris, adj = O.triangles(edge)
        ce, de, cp, dp, notr = [], [], 0, 0, 0
        ce2, de2, cp2, dp2, notr2 = [], [], 0, 0, 0
        n_u = 0
        for x, y, z in tris:
            if not (x in U and y in U and z in U):
                continue
            n_u += 1
            ca, cb = O.compose(edge[(x, y)][:2], edge[(y, z)][:2])
            da, db = edge[(x, z)][:2]
            lab = O.truth_labels(P, L, x, z, require_overlap=True)
            if not lab:
                notr += 1
            else:
                ta, tb = lab[0][0], lab[0][1] / 2.0
                if ca != ta: cp += 1
                else: ce.append(abs(cb - tb))
                if da != ta: dp += 1
                else: de.append(abs(db - tb))
            if has_cigar:
                kk = edge[(x, z)][3]
                cell = rep_cell(KO, C, kk, ck_start[kk])
                lab2 = O.local_truth(P, L, x, z, KO["x_lo"][cell])
                if not lab2:
                    notr2 += 1
                else:
                    ta, tb = lab2[0][0], lab2[0][1] / 2.0
                    if ca != ta: cp2 += 1
                    else: ce2.append(abs(cb - tb))
                    if da != ta: dp2 += 1
                    else: de2.append(abs(db - tb))
        R["D2_triangles_unique"] = n_u
        for truth, (ce_, de_, cp_, dp_, nt_) in (("anchor", (ce, de, cp, dp, notr)), ("cigar", (ce2, de2, cp2, dp2, notr2))):
            R["D2_%s_no_truth" % truth] = nt_
            R["D2_%s_composed_parity_err" % truth] = cp_
            R["D2_%s_direct_parity_err" % truth] = dp_
            _stats(R, "D2_%s_composed_err" % truth, np.array(ce_), g)
            _stats(R, "D2_%s_direct_err" % truth, np.array(de_), g)
        # ---- D3 paths (same sampled paths for both truths)
        nodes = [v for v in adj if v in U]
        nb = {v: [w for w in adj[v] if w in U] for v in nodes}
        nodes = [v for v in nodes if nb[v]]
        rng = random.Random(1)
        for ell in (2, 3, 4, 5):
            errs, perr, errs2, perr2, uncovered, got, tries = [], 0, [], 0, 0, 0, 0
            while got < 1000 and tries < 100000 and nodes:
                tries += 1
                path = [rng.choice(nodes)]
                ok = True
                for _ in range(ell):
                    cand = [w for w in nb[path[-1]] if w not in path]
                    if not cand:
                        ok = False
                        break
                    path.append(rng.choice(cand))
                if not ok:
                    continue
                p0, pl = path[0], path[-1]
                if P[p0][0][0] != P[pl][0][0]:
                    continue  # endpoints on different contigs: no truth
                got += 1
                lab_ = (1, 0.0)  # map p0 -> pl
                for v, w in zip(path[:-1], path[1:]):
                    if v < w:
                        e = edge[(v, w)][:2]
                    else:
                        a_, b_ = edge[(w, v)][:2]
                        e = (a_, -a_ * b_)
                    lab_ = O.compose(lab_, e)
                # anchored truth, expressed lo -> hi
                lab = O.truth_labels(P, L, min(p0, pl), max(p0, pl), require_overlap=False)
                lh = lab_ if p0 < pl else (lab_[0], -lab_[0] * lab_[1])
                ta, tb = lab[0][0], lab[0][1] / 2.0
                if lh[0] != ta: perr += 1
                else: errs.append(abs(lh[1] - tb))
                if has_cigar:
                    v0, w0 = path[0], path[1]
                    kk = edge[(min(v0, w0), max(v0, w0))][3]
                    cell = rep_cell(KO, C, kk, ck_start[kk])
                    x0 = KO["x_lo"][cell] if v0 < w0 else KO["x_hi"][cell]
                    G0 = O.genome_of(P[p0][0][8], int(x0))
                    xt = None if G0 is None else O.read_of(P[pl][0][8], G0)
                    if xt is None:
                        uncovered += 1
                    else:
                        sig = P[p0][0][1] * P[pl][0][1]
                        if lab_[0] != sig:
                            perr2 += 1
                        else:
                            u_pred = lab_[0] * (u(x0, L[p0]) / 2.0) + lab_[1]
                            errs2.append(abs(u_pred - u(xt, L[pl]) / 2.0))
            R["D3_len%d_paths" % ell] = got
            R["D3_len%d_attempts" % ell] = tries
            R["D3_anchor_len%d_parity_err" % ell] = perr
            _stats(R, "D3_anchor_len%d_err" % ell, np.array(errs), g)
            R["D3_cigar_len%d_uncovered" % ell] = uncovered
            R["D3_cigar_len%d_parity_err" % ell] = perr2
            _stats(R, "D3_cigar_len%d_err" % ell, np.array(errs2), g)
        out.append(R)
    return out


def write_rows(path, rows):
    cols = []
    for r in rows:
        for c in r:
            if c not in cols:
                cols.append(c)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        for r in rows:
            w.writerow(r)


def placements_for(kind, src, fasta, L):
    names = O.read_names(fasta)
    if kind == "paf":
        return O.placements_from_paf(src, names)
    return O.placements_from_tsv(src, names, L)


def ref_overlap_truth(P, U, n):
    """Pairs of reads with overlapping placements (any), for the descriptive step-1 breakdown of non-NCTC sets."""
    by = {}
    for q, pl in P.items():
        for ct, s, c2, ts, te, *_r in pl:
            by.setdefault(ct, []).append((ts, te, q))
    tp = set()
    for ct, iv in by.items():
        iv.sort()
        act = []
        for ts, te, q in iv:
            act = [(e, q2) for e, q2 in act if e > ts]
            for e, q2 in act:
                if q2 != q:
                    tp.add((min(q, q2), max(q, q2)))
            act.append((te, q))
    return tp


def gc_of(fasta):
    gc = tot = 0
    with open(fasta) as fh:
        for line in fh:
            if not line.startswith(">"):
                s = line.strip().upper(); tot += len(s); gc += s.count("G") + s.count("C")
    return gc / max(tot, 1)


def analyse_set(label, fasta, runs_root, seeds, kind, src, out_rows1, out_rows3, true_pairs=None):
    """Steps 1 and 3 for one set. true_pairs: step-1 truth labels (NCTC/malaria benchmark truth) or None -> reference overlaps."""
    for s in seeds:
        d = os.path.join(runs_root, "s%d" % s)
        L = np.fromfile(os.path.join(d, "len.bin"), np.int32).astype(np.int64)
        P, prim = placements_for(kind, src, fasta, L)
        U = O.unique_reads(P)
        tp = true_pairs if true_pairs is not None else ref_overlap_truth(P, U, len(L))
        r1, _, _ = analyse_one(label, s, d, tp, gc_of(fasta))
        out_rows1.extend(r1)
        out_rows3.extend(analyse_ref_run(label, s, d, P, prim))
        print(label, s, "done", flush=True)
