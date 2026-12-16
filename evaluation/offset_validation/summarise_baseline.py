"""Tables for Amendment S6 from sep_baseline_{cohort}.csv (set value = mean over seeds; cohort value = median over sets)."""
import csv, math, os
import numpy as np

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "offset_validation")
FIELDS = ("maxy", "log2_masks", "n_clusters_ge2", "largest_share", "no_majority", "padding_only")


def f(x):
    try:
        v = float(x); return None if math.isnan(v) else v
    except (TypeError, ValueError):
        return None


def load(c):
    fn = os.path.join(RES, "sep_baseline_%s.csv" % c)
    return list(csv.DictReader(open(fn))) if os.path.exists(fn) else []


def med(rows, fn):
    by = {}
    for r in rows:
        v = fn(r)
        if v is not None:
            by.setdefault(r["set"], []).append(v)
    vals = [np.mean(v) for v in by.values()]
    return (float(np.median(vals)), len(vals), float(np.percentile(vals, 25)), float(np.percentile(vals, 75))) if vals else (None, 0, None, None)


def fm(t, p=3):
    return "n.e." if t[0] is None else "%.*f" % (p, t[0])


def main():
    for coh in ("nctc", "sim", "ecoli", "malaria"):
        R = load(coh)
        if not R:
            continue
        print("\n### %s (%d runs; reproduce S5: %d)\n" % (coh, len(R), sum(r["reproduces_S5"] == "True" for r in R)))
        for ks in ("all", "Bdef"):
            six = med(R, lambda r: f(r["%s_six_auc" % ks])); sixr = med(R, lambda r: f(r["%s_six_reject" % ks]))
            print("**Key set %s.** Six fields: AUC %s, rejection %s\n" % (ks, fm(six), fm(sixr)))
            print("| Field | alone AUC | alone rejection | six minus field: ΔAUC | ΔRejection |")
            print("|---|---|---|---|---|")
            for fl in FIELDS:
                a = med(R, lambda r: f(r["%s_only_%s_auc" % (ks, fl)])); ar = med(R, lambda r: f(r["%s_only_%s_reject" % (ks, fl)]))
                d = med(R, lambda r: None if f(r["%s_drop_%s_auc" % (ks, fl)]) is None or f(r["%s_six_auc" % ks]) is None
                        else f(r["%s_drop_%s_auc" % (ks, fl)]) - f(r["%s_six_auc" % ks]))
                dr = med(R, lambda r: None if f(r["%s_drop_%s_reject" % (ks, fl)]) is None or f(r["%s_six_reject" % ks]) is None
                         else f(r["%s_drop_%s_reject" % (ks, fl)]) - f(r["%s_six_reject" % ks]))
                print("| %s | %s | %s | %s | %s |" % (fl, fm(a), fm(ar), fm(d, 4), fm(dr, 4)))
            if ks == "Bdef":
                for b in ("Bcov", "Bend"):
                    d = med(R, lambda r: None if f(r["Bdef_six_%s_auc" % b]) is None else f(r["Bdef_six_%s_auc" % b]) - f(r["Bdef_six_auc"]))
                    dr = med(R, lambda r: None if f(r["Bdef_six_%s_reject" % b]) is None else f(r["Bdef_six_%s_reject" % b]) - f(r["Bdef_six_reject"]))
                    ab = med(R, lambda r: f(r["Bdef_six_%s_auc" % b]))
                    print("\nSix + %s: AUC %s (ΔAUC median %s [IQR %s–%s]); Δrejection median %s" % (
                        b, fm(ab), fm(d, 4), "%.4f" % d[2] if d[2] is not None else "n.e.", "%.4f" % d[3] if d[3] is not None else "n.e.", fm(dr, 4)))
        for ft in ("B_cov", "B_end"):
            a = med(R, lambda r: f(r["%s_q2fine_auc" % ft])); sh = med(R, lambda r: f(r["%s_q2fine_share" % ft]))
            print("\nQ2 with fine strata, %s: median AUC %s (estimable sets %d; median share of false keys in estimable strata %s)" % (ft, fm(a), a[1], fm(sh)))
            if coh == "nctc":
                n60 = 0; by = {}
                for r in R:
                    v = f(r["%s_q2fine_auc" % ft])
                    if v is not None:
                        by.setdefault(r["set"], []).append(v)
                n60 = sum(np.mean(v) >= 0.60 for v in by.values())
                print("  sets >= 0.60: %d of 38" % n60)


if __name__ == "__main__":
    main()
