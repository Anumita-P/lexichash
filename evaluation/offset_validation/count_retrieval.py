"""PLAN_count_retrieval.md: recall at 5n and cost for existing rankings over the depth-14 candidate universe.

  python3 count_retrieval.py --only {nctc,sim,ecoli,malaria} [--limit N]
"""
import argparse, collections, csv, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
import ovlib as O  # noqa: E402
import d3_audit as A  # noqa: E402
import stage1_edges as S1  # noqa: E402
import stage2_retrieval as S2  # noqa: E402
import sep_features as SF  # noqa: E402
import step3_ref as S3  # noqa: E402
from step1_noref import read_sketches, K  # noqa: E402
from scorer_ablation import prefix_len  # noqa: E402

RANKS = [("maxy", None)] + [("count_ge", t) for t in (14, 16, 18, 20, 22, 24)] + [("expdecay", (0.1, 100)), ("expdecay", (0.01, 100))]


def rname(r):
    n, p = r
    return n if p is None else ("count_ge_t%d" % p if n == "count_ge" else "expdecay_d%g_k%d" % p)


def scores_for(S, n, lo, hi, neg, chunk=20000):
    H = S.shape[1]
    out = {rname(r): np.zeros(len(lo)) for r in RANKS}
    out["_count14_check"] = np.zeros(len(lo), np.int64)
    for s in range(0, len(lo), chunk):
        a, b, g = lo[s:s + chunk], hi[s:s + chunk], neg[s:s + chunk]
        y_same = np.maximum(prefix_len(S[a] ^ S[b]), prefix_len(S[a + n] ^ S[b + n]))
        y_opp = np.maximum(prefix_len(S[a] ^ S[b + n]), prefix_len(S[a + n] ^ S[b]))
        y = np.where((g == 0)[:, None], y_same, y_opp)
        ys = np.sort(y, axis=1)[:, ::-1].astype(np.float64)
        for r in RANKS:
            nm, p = r
            if nm == "maxy":
                v = ys[:, 0]
            elif nm == "count_ge":
                v = (y >= p).sum(axis=1).astype(float)
            else:
                d, k = p; kk = min(k, H)
                v = ys[:, :kk] @ ((1.0 - d) ** np.arange(kk))
            out[rname(r)][s:s + chunk] = v
    return out


def volume(S, depth):
    v = 0
    for m in range(S.shape[1]):
        pre = S[:, m] >> np.uint64(2 * (K - depth))
        _u, c = np.unique(pre, return_counts=True)
        v += int((c * (c - 1) // 2).sum())
    return v


def auc(sc, y):
    t, f = sc[y == 1], sc[y == 0]
    if len(t) < SF.MINC or len(f) < SF.MINC:
        return np.nan
    return SF.auc_two(t, f)


def analyse(run):
    label, cohort, kind, src, fa, d, s = run
    L = np.fromfile(os.path.join(d, "len.bin"), np.int32).astype(np.int64)
    P, _ = S3.placements_for(kind, src, fa, L)
    KO = O.key_offsets(d)
    n = KO["n"]
    U = O.unique_reads(P)
    T = S2.true_pairs(P, U, L)
    S = read_sketches(os.path.join(d, "sketches.txt"))
    pool = S2.read_keys(os.path.join(d, "pairwise_results.txt"))
    big = S2.read_keys(os.path.join(S2.RANK20, label, "s%d" % s, "pairwise_results.txt"))
    chk = dict(l.split() for l in open(os.path.join(S2.RANK20, label, "s%d" % s, "check.txt")))
    complete_to = int(chk["complete_down_to_level"])
    B = len(pool); cut = min(k[3] for k in pool)
    lo, hi, neg = KO["lo_k"].astype(np.int64), KO["hi_k"].astype(np.int64), KO["neg_k"].astype(np.int64)
    sc = scores_for(S, n, lo, hi, neg)
    checks = dict(count14_mismatch=int((sc["count_ge_t14"] != KO["nm_key"]).sum()),
                  maxy_below14=int((sc["maxy"] < 14).sum()))
    keys = list(zip(lo.tolist(), hi.tolist(), neg.tolist()))
    pool_set = {k[:3] for k in pool}; p2_set = {k[:3] for k in big} - pool_set
    in_p1 = np.array([k in pool_set for k in keys]); in_p2 = np.array([k in p2_set for k in keys])
    checks["pool_not_in_universe"] = len(pool_set) - int(in_p1.sum())
    pairs = sorted({(a, b) for a, b, _ in keys})
    cost = dict(universe_keys=len(keys), universe_pairs=len(pairs), pair_mask_incidences=int(KO["nm_key"].sum()),
                V14=volume(S, 14), Vcut=volume(S, cut), budget_keys=B, cutoff_level=cut, rank20_complete_down_to=complete_to)
    rows = []
    for th in S2.THRESH:
        Tt = T[th]; nT = len(Tt)
        cls = {pr: S2.pair_class(pr, U, Tt) for pr in pairs}
        yk = np.array([{"true": 1, "false": 0}.get(cls[(a, b)], -1) for a, b, _ in keys])
        R0 = dict(cohort=cohort, set=label, seed=s, threshold=th, true_pairs=nT,
                  universe_true_pairs=sum(cls[p] == "true" for p in pairs), **cost, **checks)
        R0["universe_ceiling"] = R0["universe_true_pairs"] / nT if nT else np.nan
        for r in RANKS:
            nm = rname(r); v = sc[nm]
            lv = collections.defaultdict(list)
            for i, x in enumerate(v):
                lv[x].append(keys[i])
            levels = sorted(lv.items(), reverse=True)
            full, part, kk, low = S2.fill(levels, lambda k: True, B)
            e_, b_, w_, occ = S2.recall_stats(full, part, kk, cls, Tt, max(nT, 1))
            judged = occ["true"] + occ["false"]
            R = dict(R0, ranking=nm, recall_exp=e_ if nT else np.nan, recall_best=b_ if nT else np.nan,
                     recall_worst=w_ if nT else np.nan, precision_exp=occ["true"] / judged if judged else np.nan,
                     selected_unjudged_exp=occ["unjudged"], boundary_score=low, boundary_tied=len(part), boundary_slots=kk)
            jm = yk >= 0
            R["auc_universe"] = auc(v[jm], yk[jm])
            R["auc_P1"] = auc(v[jm & in_p1], yk[jm & in_p1])
            R["auc_P2"] = auc(v[jm & in_p2], yk[jm & in_p2])
            rows.append(R)
    return rows


def main(a):
    rs = [r for r in S1.runs() if r[1] == a.only]
    if a.limit:
        rs = rs[:a.limit]
    rows = []
    for r in rs:
        rows += analyse(r)
        print(r[0], r[6], "done", flush=True)
    fn = os.path.join(SF.RES, ("count_retrieval_%s%s.csv") % (a.only, "_test" if a.limit else ""))
    cols = []
    for R in rows:
        cols += [c for c in R if c not in cols]
    with open(fn, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols); w.writeheader(); w.writerows(rows)
    print("wrote", fn)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", required=True, choices=["nctc", "sim", "ecoli", "malaria"])
    ap.add_argument("--limit", type=int, default=0)
    main(ap.parse_args())
