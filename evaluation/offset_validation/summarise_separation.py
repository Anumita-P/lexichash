"""Apply PLAN_feature_separation.md section 5 (with S4) to separation_{cohort}.csv; prints tables for SEPARATION.md.

  python3 summarise_separation.py
"""
import csv, math, os, statistics as st
import numpy as np

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "offset_validation")
FEATS = ("A_top", "A_med", "B_cov", "B_end")


def f(x):
    try:
        v = float(x)
        return v if not math.isnan(v) else None
    except (TypeError, ValueError):
        return None


def load(c):
    fn = os.path.join(RES, "separation_%s.csv" % c)
    return list(csv.DictReader(open(fn))) if os.path.exists(fn) else []


def set_values(rows, col, pop="P1", th="theta02"):
    """{set: (mean over estimable seeds or None, [seed values])}"""
    by = {}
    for r in rows:
        if r["pop"] == pop and r["threshold"] == th:
            by.setdefault(r["set"], []).append(f(r.get(col)))
    return {s: (np.mean([v for v in vs if v is not None]) if any(v is not None for v in vs) else None, vs) for s, vs in by.items()}


def crit(rows_n, col_auc, col_rej):
    sv = set_values(rows_n, col_auc)
    est = [v for v, _ in sv.values() if v is not None]
    med = float(np.median(est)) if est else None
    n60 = sum(v is not None and v >= 0.60 for v, _ in sv.values())
    iqr = (float(np.percentile(est, 25)), float(np.percentile(est, 75))) if est else (None, None)
    sds = [np.std([x for x in vs if x is not None], ddof=1) for _v, vs in sv.values() if sum(x is not None for x in vs) >= 2]
    rv = [v for v, _ in set_values(rows_n, col_rej).values() if v is not None]
    rej = float(np.median(rv)) if rv else None
    return dict(med=med, n60=n60, nsets=len(sv), nest=len(est), iqr=iqr, seed_sd=float(np.median(sds)) if sds else None,
                rej=rej, i=(med is not None and med >= 0.70 and n60 >= 30), iii=(rej is not None and rej >= 0.30))


def other(rows, col, sets=None):
    sv = set_values(rows, col)
    vals = [v for s, (v, _) in sv.items() if v is not None and (sets is None or s in sets)]
    return float(np.mean(vals)) if vals else None, {s: v for s, (v, _) in sv.items() if sets is None or s in sets}


def fmt(x, p=3):
    return "n.e." if x is None else ("%.*f" % (p, x))


def main():
    N, Sm, E, M = load("nctc"), load("sim"), load("ecoli"), load("malaria")
    hifi = {"ecoli_hifi_w1", "ecoli_hifi_w2", "ecoli_hifi_w3"}; ont = {"ecoli_ont_w1", "ecoli_ont_w2", "ecoli_ont_w3"}
    print("## Decision table (P1, theta >= 0.2)\n")
    print("| Feature | Q | NCTC median AUC [IQR] | sets >= 0.60 (of 38; estimable) | seed SD | Pf | E. coli HiFi | E. coli ONT | "
          "NCTC median rejection | (i) | (ii) | (iii) |")
    print("|---|---|---|---|---|---|---|---|---|---|---|---|")
    verdict = {}
    for ft in FEATS:
        res = {}
        for q in ("q1", "q2"):
            c = crit(N, "%s_%s_auc" % (ft, q), "%s_reject" % ft)
            pf, _ = other(M, "%s_%s_auc" % (ft, q))
            eh, _ = other(E, "%s_%s_auc" % (ft, q), hifi)
            eo, _ = other(E, "%s_%s_auc" % (ft, q), ont)
            ii = all(v is not None and v > 0.5 for v in (pf, eh, eo))
            res[q] = (c, ii)
            print("| %s | %s | %s [%s–%s] | %d (%d) | %s | %s | %s | %s | %s | %s | %s | %s |" % (
                ft, q.upper(), fmt(c["med"]), fmt(c["iqr"][0]), fmt(c["iqr"][1]), c["n60"], c["nest"], fmt(c["seed_sd"]),
                fmt(pf), fmt(eh), fmt(eo), fmt(c["rej"]), "yes" if c["i"] else "no", "yes" if ii else "no",
                "yes" if c["iii"] else "no"))
        c2, ii2 = res["q2"]; c1, ii1 = res["q1"]
        if c2["i"] and ii2 and c2["iii"]:
            verdict[ft] = "worth algorithmic development"
        elif c1["i"] and ii1 and c1["iii"]:
            verdict[ft] = "redundant with existing fields"
        else:
            verdict[ft] = "negative result"
    print("\nVerdicts:", verdict)
    # sensitivity: other thresholds and P2, Q2 median
    print("\n## Q2 median NCTC AUC by truth threshold and population\n")
    print("| Feature | P1 θ≥0.2 | P1 ≥1,000 bp | P1 >0 bp | P2 θ≥0.2 |")
    print("|---|---|---|---|---|")
    for ft in FEATS:
        vals = []
        for pop, th in (("P1", "theta02"), ("P1", "a1000"), ("P1", "o0"), ("P2", "theta02")):
            sv = [v for v, _ in set_values(N, "%s_q2_auc" % ft, pop, th).values() if v is not None]
            vals.append(fmt(float(np.median(sv))) if sv else "n.e.")
        print("| %s | %s |" % (ft, " | ".join(vals)))
    print("\n## Simulations (error-free), Q1 / Q2 median AUC\n")
    for ft in FEATS:
        a = [v for v, _ in set_values(Sm, "%s_q1_auc" % ft).values() if v is not None]
        b = [v for v, _ in set_values(Sm, "%s_q2_auc" % ft).values() if v is not None]
        print("- %s: Q1 %s, Q2 %s (estimable sets %d / %d)" % (ft, fmt(np.median(a)) if a else "n.e.", fmt(np.median(b)) if b else "n.e.", len(a), len(b)))
    print("\n## CV sensitivity (P1, θ≥0.2), median over NCTC sets of ΔAUC\n")
    for ft in ("A", "B"):
        for coh, R in (("NCTC", N), ("sim", Sm), ("ecoli", E), ("Pf", M)):
            v = [x for x, _ in set_values(R, "cv_%s_delta" % ft).values() if x is not None]
            b = [x for x, _ in set_values(R, "cv_%s_base" % ft).values() if x is not None]
            print("- %s %s: base AUC %s, ΔAUC median %s (sets %d)" % (ft, coh, fmt(np.median(b)) if b else "n.e.", fmt(np.median(v), 4) if v else "n.e.", len(v)))
    print("\n## By kind of false key (NCTC, P1, θ≥0.2, Q1)\n")
    for ft in FEATS:
        a = [v for v, _ in set_values(N, "%s_q1_auc_nonov" % ft).values() if v is not None]
        b = [v for v, _ in set_values(N, "%s_q1_auc_ovlow" % ft).values() if v is not None]
        print("- %s: non-overlapping %s (sets %d); overlapping below θ %s (sets %d)" % (ft, fmt(np.median(a)) if a else "n.e.", len(a), fmt(np.median(b)) if b else "n.e.", len(b)))
    P1 = [r for r in N if r["pop"] == "P1" and r["threshold"] == "theta02"]
    tot = lambda col: sum(int(float(r[col])) for r in P1 if r.get(col) not in (None, ""))
    print("\nNCTC P1 keys: true %d, false %d (non-overlapping %d, overlapping below θ %d), unjudged %d" % (
        tot("n_true"), tot("n_false"), tot("n_false_nonov"), tot("n_false_ovlow"), tot("unjudged")))
    print("B undefined: true %d (lt3 %d, noI %d), false %d (lt3 %d, noI %d)" % (
        tot("B_undef_true"), tot("B_undef_true_lt3"), tot("B_undef_true_noI"), tot("B_undef_false"), tot("B_undef_false_lt3"), tot("B_undef_false_noI")))
    for cl in ("true", "false"):
        print("B undefined %s by matching-mask bin (1-2,3-4,5-8,9-16,>16):" % cl, [tot("B_undef_%s_nm%d" % (cl, i)) for i in range(5)])
    print("checks: maxy_mismatch %d, ncl2_mismatch %d, missing %d (all cohorts)" % tuple(
        sum(int(r[c]) for R in (N, Sm, E, M) for r in R) for c in ("maxy_mismatch", "ncl2_mismatch", "missing")))
    print("\n## Copy number (NCTC non-overlapping false keys, P1, θ≥0.2)\n")
    print("total %d, MAXY<20 %d, bad %d, 0 copies %d, 1 copy %d, 2 copies %d, >=3 copies %d" % tuple(
        tot(c) for c in ("cn_nonov_false", "cn_maxy_lt20", "cn_bad", "cn_c0", "cn_c1", "cn_c2", "cn_c3")))
    for c_ in ("c2", "c3"):
        v = [x for x, _ in set_values(N, "A_top_q1_auc_%s" % c_).values() if x is not None]
        print("- A_top Q1 AUC, true vs false with %s: median %s (estimable sets %d)" % (c_, fmt(np.median(v)) if v else "n.e.", len(v)))
    print("\n## B_cov of keys by agreeing-mask bin (median over NCTC / sim runs of per-run percentiles)\n")
    for coh, R in (("NCTC", N), ("sim", Sm)):
        PR = [r for r in R if r["pop"] == "P1" and r["threshold"] == "theta02"]
        for bi, nm in enumerate(("3–4", "5–8", "9–16", ">16")):
            g = lambda col: fmt(np.nanmedian([f(r.get(col)) if f(r.get(col)) is not None else np.nan for r in PR]), 2)
            print("- %s %s: true p10/p50/p90 %s/%s/%s; false p50 %s" % (coh, nm, g("Bcov_true_ag%d_p10" % bi), g("Bcov_true_ag%d_p50" % bi),
                                                                     g("Bcov_true_ag%d_p90" % bi), g("Bcov_false_ag%d_p50" % bi)))


if __name__ == "__main__":
    main()
