"""Tables for COUNT_RETRIEVAL.md from count_retrieval_{cohort}.csv (set value = mean over seeds; cohort = median over sets)."""
import csv, math, os
import numpy as np

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "offset_validation")
ORDER = ["maxy", "count_ge_t14", "expdecay_d0.1_k100", "expdecay_d0.01_k100", "count_ge_t16", "count_ge_t18", "count_ge_t20",
         "count_ge_t22", "count_ge_t24"]


def f(x):
    try:
        v = float(x); return None if math.isnan(v) else v
    except (TypeError, ValueError):
        return None


def setmed(rows, fn, sets=None):
    by = {}
    for r in rows:
        if sets is not None and r["set"] not in sets:
            continue
        v = fn(r)
        if v is not None:
            by.setdefault(r["set"], []).append(v)
    vals = [np.mean(v) for v in by.values()]
    return (float(np.median(vals)), float(np.percentile(vals, 25)), float(np.percentile(vals, 75)), len(vals)) if vals else (None,) * 3 + (0,)


def fm(t, p=3, pct=False):
    if t[0] is None:
        return "n.e."
    return ("%.1f" % (100 * t[0])) if pct else ("%.*f" % (p, t[0]))


def main():
    for coh in ("nctc", "sim", "ecoli", "malaria"):
        fn = os.path.join(RES, "count_retrieval_%s.csv" % coh)
        if not os.path.exists(fn):
            continue
        R = list(csv.DictReader(open(fn)))
        groups = [(coh, None)]
        if coh == "ecoli":
            groups = [("ecoli HiFi", {"ecoli_hifi_w1", "ecoli_hifi_w2", "ecoli_hifi_w3"}),
                      ("ecoli ONT", {"ecoli_ont_w1", "ecoli_ont_w2", "ecoli_ont_w3"})]
        chk = [sum(int(r[c]) for r in R) for c in ("count14_mismatch", "maxy_below14", "pool_not_in_universe")]
        print("\n## %s: %d rows; checks (count14 mismatch, maxy < 14, pool keys missing) = %s" % (coh, len(R), chk))
        for g, sets in groups:
            P = [r for r in R if r["threshold"] == "theta02"]
            base = {(r["set"], r["seed"]): f(r["recall_exp"]) for r in P if r["ranking"] == "maxy"}
            print("\n### %s (θ ≥ 0.2)\n" % g)
            print("| Ranking | Recall exp. (median [IQR]) | Gain over MAXY, pp [IQR] | best–worst gap, pp | Precision | Tied at boundary / B | AUC universe | AUC P1 | AUC P2 |")
            print("|---|---|---|---|---|---|---|---|---|")
            for rk in ORDER:
                Q = [r for r in P if r["ranking"] == rk]
                rec = setmed(Q, lambda r: f(r["recall_exp"]), sets)
                gain = setmed(Q, lambda r: None if f(r["recall_exp"]) is None else 100 * (f(r["recall_exp"]) - base[(r["set"], r["seed"])]), sets)
                gap = setmed(Q, lambda r: None if f(r["recall_best"]) is None else 100 * (f(r["recall_best"]) - f(r["recall_worst"])), sets)
                pr = setmed(Q, lambda r: f(r["precision_exp"]), sets)
                tie = setmed(Q, lambda r: int(r["boundary_tied"]) / int(r["budget_keys"]), sets)
                au = [setmed(Q, lambda r, c=c: f(r[c]), sets) for c in ("auc_universe", "auc_P1", "auc_P2")]
                print("| %s | %s [%s–%s] | %s [%s–%s] | %s | %s | %s | %s | %s | %s |" % (
                    rk, fm(rec), "%.3f" % rec[1] if rec[1] is not None else "", "%.3f" % rec[2] if rec[2] is not None else "",
                    fm(gain, 1), "%.1f" % gain[1] if gain[1] is not None else "", "%.1f" % gain[2] if gain[2] is not None else "",
                    fm(gap, 1), fm(pr), fm(tie, 2), fm(au[0]), fm(au[1]), fm(au[2])))
            for th in ("a1000", "o0"):
                Pt = [r for r in R if r["threshold"] == th]
                bt = {(r["set"], r["seed"]): f(r["recall_exp"]) for r in Pt if r["ranking"] == "maxy"}
                s_ = []
                for rk in ("count_ge_t14", "expdecay_d0.1_k100"):
                    Q = [r for r in Pt if r["ranking"] == rk]
                    gn = setmed(Q, lambda r: None if f(r["recall_exp"]) is None else 100 * (f(r["recall_exp"]) - bt[(r["set"], r["seed"])]), sets)
                    s_.append("%s %s pp" % (rk, fm(gn, 1)))
                print("- %s: gain over MAXY: %s" % (th, "; ".join(s_)))
            Q = [r for r in P if r["ranking"] == "maxy"]
            ceil = setmed(Q, lambda r: f(r["universe_ceiling"]), sets)
            uk = setmed(Q, lambda r: int(r["universe_keys"]) / int(r["budget_keys"]), sets)
            inc = setmed(Q, lambda r: int(r["pair_mask_incidences"]) / int(r["budget_keys"]), sets)
            v14 = setmed(Q, lambda r: int(r["V14"]) / max(int(r["Vcut"]), 1), sets)
            v14b = setmed(Q, lambda r: int(r["V14"]) / int(r["budget_keys"]), sets)
            vcb = setmed(Q, lambda r: int(r["Vcut"]) / int(r["budget_keys"]), sets)
            cut = setmed(Q, lambda r: int(r["cutoff_level"]), sets)
            print("- universe ceiling recall %s; universe keys / B %s; pair-mask incidences / B %s" % (fm(ceil), fm(uk, 1), fm(inc, 1)))
            print("- V(14) / V(cutoff) %s; V(14) / B %s; V(cutoff) / B %s; cutoff level (median) %s" % (fm(v14, 1), fm(v14b, 1), fm(vcb, 1), fm(cut, 0)))


if __name__ == "__main__":
    main()
