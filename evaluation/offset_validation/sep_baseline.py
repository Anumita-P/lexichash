"""Amendment S6 of PLAN_feature_separation.md: where the S5 baseline AUC comes from, and B under finer strata.

  python3 sep_baseline.py --only {nctc,sim,ecoli,malaria}

P1, theta >= 0.2. Features from sep_features.py's functions; each run must reproduce its committed key counts and S5 baseline.
"""
import argparse, csv, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
import sep_features as SF  # noqa: E402
import ovlib as O  # noqa: E402
import d3_audit as A  # noqa: E402
import stage1_edges as S1  # noqa: E402
import stage2_retrieval as S2  # noqa: E402

FIELDS = ("maxy", "log2_masks", "n_clusters_ge2", "largest_share", "no_majority", "padding_only")
FINE = [(v, v) for v in range(1, 17)] + [(17, 20), (21, 24), (25, 32), (33, 40), (41, 48), (49, 64), (65, 80), (81, 96),
                                          (97, 128), (129, 192), (193, 256), (257, 10 ** 9)]


def p1_records(run):
    """Exactly the P1 record construction of sep_features.analyse."""
    label, cohort, kind, src, fa, d, s = run
    L, P, KO, C = A.load(run)
    CE = SF.cells_ext(d, KO)
    KO["cy"] = CE["c_y"]
    U = O.unique_reads(P)
    T = S2.true_pairs(P, U, L)
    pool = S2.read_keys(os.path.join(d, "pairwise_results.txt"))
    c_cut = min(k[3] for k in pool)
    kt = S2.key_table(label, s)
    n = KO["n"]
    kidx = {int(u): i for i, u in enumerate(KO["uk"])}
    ck_s = np.searchsorted(C["ckey"], np.arange(len(KO["uk"])), side="left")
    ck_e = np.searchsorted(C["ckey"], np.arange(len(KO["uk"])), side="right")
    maxy, a_top, a_med, _tc = SF.key_A(KO, CE)
    recs = []
    for k in pool:
        i = kidx[(k[0] * n + k[1]) * 2 + k[2]]
        tr = kt[k[:3]]
        b = SF.key_BC(i, KO, C, ck_s, ck_e, L)
        recs.append(dict(i=i, lo=k[0], hi=k[1], maxy=int(maxy[i]), nm=int(KO["nm_key"][i]), ncl2=int(C["n_cl2"][i]),
                         pad=tr[2] < c_cut, **b))
    cls = [S2.pair_class((r["lo"], r["hi"]), U, T["theta02"]) for r in recs]
    J = [r for r, c in zip(recs, cls) if c != "unjudged"]
    y = np.array([1 if c == "true" else 0 for c in cls if c != "unjudged"])
    return J, y, n


def cv_models(Xs, y, lo, hi, n_reads, seed):
    """S5 folds and procedure for several feature matrices at once: {name: (auc, false-key rejection at true p10)}."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import roc_auc_score
    from sklearn.preprocessing import StandardScaler
    rng = np.random.default_rng(20261216 + seed)
    fold = rng.integers(0, 5, n_reads)
    fl, fh = fold[lo], fold[hi]
    pred = {k: [] for k in Xs}; yt = []
    for f_ in range(5):
        te = (fl == f_) & (fh == f_); tr = (fl != f_) & (fh != f_)
        if te.sum() == 0 or len(np.unique(y[tr])) < 2:
            continue
        for k, X in Xs.items():
            sc = StandardScaler().fit(X[tr])
            m = LogisticRegression(C=1.0, solver="lbfgs", max_iter=2000).fit(sc.transform(X[tr]), y[tr])
            pred[k].append(m.predict_proba(sc.transform(X[te]))[:, 1])
        yt.append(y[te])
    out = {}
    if not yt:
        return {k: (np.nan, np.nan) for k in Xs}, 0, 0
    yt = np.concatenate(yt); nt, nf = int((yt == 1).sum()), int((yt == 0).sum())
    for k in Xs:
        if nt < SF.MINC or nf < SF.MINC:
            out[k] = (np.nan, np.nan); continue
        p = np.concatenate(pred[k])
        thr = np.percentile(p[yt == 1], 10)
        out[k] = (roc_auc_score(yt, p), float((p[yt == 0] < thr).mean()))
    return out, nt, nf


def analyse(run):
    label, cohort, kind, src, fa, d, s = run
    J, y, n = p1_records(run)
    base = np.array([[r["maxy"], np.log2(r["nm"]), r["ncl2"], r["largest_share"], r["nomaj"], r["pad"]] for r in J], float)
    lo = np.array([r["lo"] for r in J]); hi = np.array([r["hi"] for r in J])
    Bdef = np.array([not np.isnan(r["B_cov"]) for r in J])
    R = dict(cohort=cohort, set=label, seed=s, n_true=int((y == 1).sum()), n_false=int((y == 0).sum()),
             n_true_Bdef=int(((y == 1) & Bdef).sum()), n_false_Bdef=int(((y == 0) & Bdef).sum()))
    for ks, sel in (("all", np.ones(len(J), bool)), ("Bdef", Bdef)):
        ix = np.flatnonzero(sel)
        X = base[ix]
        Xs = {"six": X}
        for j, f_ in enumerate(FIELDS):
            Xs["only_" + f_] = X[:, [j]]
            Xs["drop_" + f_] = np.delete(X, j, axis=1)
        if ks == "Bdef":
            bc = np.array([[J[j]["B_cov"]] for j in ix]); be = np.array([[J[j]["B_end"]] for j in ix])
            Xs["six_Bcov"] = np.c_[X, bc]; Xs["six_Bend"] = np.c_[X, be]
        res, nt, nf = cv_models(Xs, y[ix], lo[ix], hi[ix], n, s)
        R["%s_test_true" % ks], R["%s_test_false" % ks] = nt, nf
        for k, (a_, rj) in res.items():
            R["%s_%s_auc" % (ks, k)] = a_; R["%s_%s_reject" % (ks, k)] = rj
    # finer strata for B (Q2 form, S6)
    mx = np.array([r["maxy"] for r in J])
    combo = np.array([4 * r["amb"] + 2 * r["nomaj"] + r["pad"] for r in J])
    nmf = np.array([SF.binof(r["nm"], FINE) for r in J]); agf = np.array([SF.binof(r["n_agree"], FINE) for r in J])
    sub = np.flatnonzero(Bdef)
    for ft in ("B_cov", "B_end"):
        sc = SF.SIGN[ft] * np.array([r[ft] for r in J], float)
        strata = [(mx[j], agf[j], combo[j], nmf[j]) for j in sub]
        R["%s_q2fine_auc" % ft], R["%s_q2fine_share" % ft] = SF.strat_auc(sc[sub], y[sub], strata, {}, None)
    return R


def main(a):
    rs = [r for r in S1.runs() if r[1] == a.only]
    ref = {(r["set"], int(r["seed"])): r for r in csv.DictReader(open(os.path.join(SF.RES, "separation_%s.csv" % a.only)))
           if r["pop"] == "P1" and r["threshold"] == "theta02"}
    rows = []
    for r in rs:
        R = analyse(r)
        R0 = ref[(r[0], r[6])]
        ok_counts = R["n_true"] == int(R0["n_true"]) and R["n_false"] == int(R0["n_false"])
        b0 = float(R0["cv_A_base"]) if R0["cv_A_base"] not in ("", "nan") else np.nan
        ok_base = (np.isnan(b0) and np.isnan(R["all_six_auc"])) or abs(R["all_six_auc"] - b0) < 1e-9
        R["reproduces_S5"] = bool(ok_counts and ok_base)
        rows.append(R)
        print(r[0], r[6], "ok" if R["reproduces_S5"] else "MISMATCH", flush=True)
    fn = os.path.join(SF.RES, "sep_baseline_%s.csv" % a.only)
    cols = []
    for R in rows:
        cols += [c for c in R if c not in cols]
    with open(fn, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols); w.writeheader(); w.writerows(rows)
    print("wrote", fn)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", required=True, choices=["nctc", "sim", "ecoli", "malaria"])
    main(ap.parse_args())
