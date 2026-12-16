"""PLAN_prefix_filter_volume.md: depth-14 collision volume avoided by rare-first prefix filtering (measurement only).

  python3 prefix_volume.py --only {nctc,sim,ecoli,malaria} [--limit N]
"""
import argparse, csv, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
import ovlib as O  # noqa: E402
import stage1_edges as S1  # noqa: E402
import sep_features as SF  # noqa: E402
from step1_noref import read_sketches, K  # noqa: E402

SMALL = 64


def bucket_pairs(rows_sorted, grp_start, grp_len):
    """All unordered pairs within groups of a sorted row array; returns (a, b) row indices."""
    A, B = [], []
    small = grp_len <= SMALL
    pos_in = np.repeat(np.arange(len(grp_len)), grp_len)
    gl = grp_len[pos_in]
    idx = np.arange(len(rows_sorted))
    first = grp_start[pos_in]
    for d in range(1, min(SMALL, int(grp_len.max()) if len(grp_len) else 1)):
        j = idx + d
        ok = (j < len(rows_sorted)) & small[pos_in] & ((idx - first) + d < gl)
        A.append(rows_sorted[idx[ok]]); B.append(rows_sorted[j[ok]])
    for g in np.flatnonzero(~small):
        r = rows_sorted[grp_start[g]:grp_start[g] + grp_len[g]]
        i, j = np.triu_indices(len(r), 1)
        A.append(r[i]); B.append(r[j])
    if not A:
        return np.zeros(0, np.int64), np.zeros(0, np.int64)
    return np.concatenate(A), np.concatenate(B)


def groups(vals):
    o = np.argsort(vals, kind="stable")
    v = vals[o]
    st = np.flatnonzero(np.r_[True, v[1:] != v[:-1]])
    ln = np.diff(np.r_[st, len(v)])
    return o, st, ln


def volume(pre, keep, n):
    """Collisions (row pairs from different reads sharing a bucket) among rows with keep=True, summed over masks."""
    tot = 0
    for m in range(pre.shape[1]):
        k = keep[:, m]
        v = pre[k, m]
        _u, c = np.unique(v, return_counts=True)
        tot += int((c * (c - 1) // 2).sum())
        same = k[:n] & k[n:] & (pre[:n, m] == pre[n:, m])
        tot -= int(same.sum())
    return tot


def analyse(run, sB, cut):
    label, cohort, kind, src, fa, d, s = run
    S = read_sketches(os.path.join(d, "sketches.txt"))
    rows, H = S.shape; n = rows // 2
    pre = S >> np.uint64(2 * (K - 14))
    size = np.zeros((rows, H), np.int64)
    for m in range(H):
        _u, inv, c = np.unique(pre[:, m], return_inverse=True, return_counts=True)
        size[:, m] = c[inv]
    tau = int(sB)
    slots = np.concatenate([size[:n], size[n:]], axis=1)                   # (n, 2H): + slots then - slots
    lab = np.r_[np.arange(H) * 2, np.arange(H) * 2 + 1]                     # mask, then strand label
    comp = slots * (2 * H) + lab[None, :]
    drop = tau - 1
    inpref = np.ones((n, 2 * H), bool)
    if drop > 0:
        worst = np.argpartition(-comp, drop - 1, axis=1)[:, :drop]
        np.put_along_axis(inpref, worst, False, axis=1)
    keep = np.concatenate([inpref[:, :H], inpref[:, H:]], axis=0)          # back to rows
    allk = np.ones_like(keep)
    V = volume(pre, allk, n); E = volume(pre, keep, n)
    precut = S >> np.uint64(2 * (K - cut))
    Vcut = volume(precut, allk, n)
    # candidates (distinct keys with >= 1 enumerated collision)
    cand = []; npairs = 0
    for m in range(H):
        rr = np.flatnonzero(keep[:, m])
        o, st, ln = groups(pre[rr, m])
        a, b = bucket_pairs(rr[o], st, ln)
        ra, rb = a % n, b % n
        ok = ra != rb
        a, b, ra, rb = a[ok], b[ok], ra[ok], rb[ok]
        npairs += len(a)
        lo, hi = np.minimum(ra, rb), np.maximum(ra, rb)
        neg = ((a >= n) != (b >= n)).astype(np.int64)
        cand.append(np.unique((lo * n + hi) * 2 + neg))
        if len(cand) > 32:
            cand = [np.unique(np.concatenate(cand))]
    cand = np.unique(np.concatenate(cand)) if cand else np.zeros(0, np.int64)
    assert npairs == E, (npairs, E)
    KO = O.key_offsets(d)
    need = KO["uk"][KO["nm_key"] >= tau]
    missing = int((~np.isin(need, cand)).sum())
    return dict(cohort=cohort, set=label, seed=s, n_reads=n, tau=tau, prefix_len=2 * H - tau + 1, cutoff_level=cut,
                V14=V, enumerated=E, avoided_share=1 - E / V if V else np.nan, Vcut=Vcut, E_over_Vcut=E / Vcut if Vcut else np.nan,
                V14_over_Vcut=V / Vcut if Vcut else np.nan, universe_keys=len(KO["uk"]), candidates=len(cand),
                cand_share=len(cand) / len(KO["uk"]), keys_ge_tau=len(need), missing_ge_tau=missing)


def main(a):
    ref = {(r["set"], int(r["seed"])): r for r in csv.DictReader(open(os.path.join(SF.RES, "count_retrieval_%s.csv" % a.only)))
           if r["threshold"] == "theta02" and r["ranking"] == "count_ge_t14"}
    rs = [r for r in S1.runs() if r[1] == a.only]
    if a.limit:
        rs = rs[:a.limit]
    rows = []
    for r in rs:
        R0 = ref[(r[0], r[6])]
        R = analyse(r, float(R0["boundary_score"]), int(R0["cutoff_level"]))
        rows.append(R)
        print(r[0], r[6], "tau", R["tau"], "avoided %.3f" % R["avoided_share"], "missing", R["missing_ge_tau"], flush=True)
    fn = os.path.join(SF.RES, "prefix_volume_%s%s.csv" % (a.only, "_test" if a.limit else ""))
    with open(fn, "w", newline="") as fh:
        w = csv.DictWriter(fh, list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    print("wrote", fn)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", required=True, choices=["nctc", "sim", "ecoli", "malaria"])
    ap.add_argument("--limit", type=int, default=0)
    main(ap.parse_args())
