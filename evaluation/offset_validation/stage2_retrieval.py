"""Stage 2 of PLAN_edge_truth_and_retrieval.md (with Amendments A1-A4 and the frozen A0): retrieval consequence of false pairs.

  python3 stage2_retrieval.py --only {nctc,sim,ecoli,malaria} [--out DIR]

Units (A2): a key is one pool line (read i, read j, orientation); a pair is the unordered (i, j). Budget counts keys; recall
counts distinct pairs. Pair class from unique placements: true (theta >= 0.2 by the lh_eval formula, A0), false (both reads
uniquely placed, not true), unjudged (a read not uniquely placed; never false). Sensitivity thresholds: a >= 1000, o > 0.

Pools (A3), each with expected / best / worst pair recall over tie order at its partial level, and expected key occupancy:
  original   all keys, budget B = the pool's line count, in MAXY order from the 20n list
  oracle     keys of false pairs removed, refilled
  padding    the pool's padding-only keys (step 1: in pool, maxy_real < c) removed, refilled
  ceiling    every key of the 20n list (recall only)
plus the pool as the program wrote it. Denominator: every true pair among uniquely placed reads, from all placements.
"""
import argparse, collections, csv, gzip, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
import ovlib as O  # noqa: E402
import step3_ref as S3  # noqa: E402
import d3_audit as A  # noqa: E402
import stage1_edges as S1  # noqa: E402
import lh_eval as E  # noqa: E402

G = 500
RANK20 = "/home/claude/ov/rank20"
KEYS = "/home/claude/ov/step1/keys"
RES = A.RES
THRESH = ("theta02", "a1000", "o0")
SJS_GT = "/home/claude/ov/nctc/%s/gt.txt"
PF_GT = "/home/claude/lexichash/LexicHash_1/LexicHash/data/p_falciparum/ground_truth.txt"


def read_keys(fn):
    """[(lo, hi, neg, maxy)] in file order, 0-based reads (pairwise_results.txt is 1-based)."""
    out = []
    for line in open(fn):
        p = line.split()
        if len(p) >= 4:
            a, b = int(p[0]) - 1, int(p[1]) - 1
            out.append((min(a, b), max(a, b), 1 if p[3] == "-" else 0, int(p[2])))
    return out


def true_pairs(P, U, L):
    """{threshold: set of (i, j)} among uniquely placed reads (A0, frozen)."""
    by = collections.defaultdict(list)
    for v in U:
        ct, _sg, _c2, ts, te = P[v][0][:5]
        by[ct].append((ts, te, v))
    T = {t: set() for t in THRESH}
    for ct, iv in by.items():
        iv.sort()
        for p_, (si, ei, i) in enumerate(iv):
            for sj, ej, j in iv[p_ + 1:]:
                if sj >= ei:
                    break
                o = min(ei, ej) - max(si, sj)
                if o <= 0:
                    continue
                key = (min(i, j), max(i, j))
                T["o0"].add(key)
                a = o * np.mean([L[i] / (ei - si), L[j] / (ej - sj)])
                if a >= 1000:
                    T["a1000"].add(key)
                den = L[i] + L[j] - a
                if den > 0 and a / den >= 0.2:
                    T["theta02"].add(key)
    return T


def pair_class(pr, U, T):
    if pr[0] not in U or pr[1] not in U:
        return "unjudged"
    return "true" if pr in T else "false"


def fill(levels, eligible, B):
    """levels: [(maxy, [key, ...])] descending. Returns (full keys, partial keys E, k, lowest level used)."""
    full, left = [], B
    for lv, ks in levels:
        e = [k for k in ks if eligible(k)]
        if len(e) <= left:
            full += e; left -= len(e)
            if left == 0:
                return full, [], 0, lv
        else:
            return full, e, left, lv
    return full, [], 0, levels[-1][0] if levels else None


def recall_stats(full, part, k, cls, T, nT):
    """Expected, best and worst number of distinct true pairs covered; expected key occupancy by class."""
    pr = lambda key: (key[0], key[1])
    covered = {pr(x) for x in full if cls[pr(x)] == "true"}
    occ = collections.Counter(cls[pr(x)] for x in full)
    m = len(part)
    exp = best = worst = len(covered)
    if m and k:
        r = collections.Counter(pr(x) for x in part if cls[pr(x)] == "true" and pr(x) not in covered)
        for _p, rr in r.items():
            q = 1.0
            for t in range(rr):
                q *= (m - k - t) / (m - t) if m - k - t > 0 else 0.0
            exp += 1 - q
        best += min(k, len(r))
        z = m - sum(r.values())  # keys that add no new true pair
        need = max(0, k - z)
        got = 0
        for rr in sorted(r.values(), reverse=True):
            if need <= 0:
                break
            need -= rr; got += 1
        worst += got
        for c, n in collections.Counter(cls[pr(x)] for x in part).items():
            occ[c] += k * n / m
    return exp / nT, best / nT, worst / nT, occ


def chosen_verdict(P, KO, C, kk, ck_s, ck_e, lo, hi, a):
    """Genome-position verdict on the median-chosen cluster of a key (as A3, Addendum 5); None if unknown."""
    vals = C["bb"][C["st"][kk]:C["st"][kk] + KO["nm_key"][kk]]
    m = np.median(vals)
    cs = list(range(ck_s[kk], ck_e[kk]))
    if not cs:
        return None
    inside = [c for c in cs if C["cmin"][c] <= m <= C["cmax"][c]]
    ch = inside[0] if inside else min(cs, key=lambda c: min(abs(C["cmin"][c] - m), abs(C["cmax"][c] - m)))
    cell = S3.rep_cell(KO, C, kk, ch)
    xl, xh = KO["x_lo"][cell], KO["x_hi"][cell]
    pl, ph = P[lo][0], P[hi][0]
    if pl[8] is not None and ph[8] is not None:
        Gl, Gh = O.genome_of(pl[8], int(xl)), O.genome_of(ph[8], int(xh))
    else:
        Gl, Gh = S1.gpos_linear(pl, xl), S1.gpos_linear(ph, xh)
    if Gl is None or Gh is None:
        return None
    return pl[0] == ph[0] and pl[1] * ph[1] == a and abs(Gl - Gh) <= G


def key_table(label, s):
    fn = os.path.join(KEYS, "%s_s%d.csv.gz" % (label, s))
    out = {}
    with gzip.open(fn, "rt") as fh:
        for r in csv.DictReader(fh):
            if r["gap"] == str(G):
                out[(int(r["lo"]), int(r["hi"]), int(r["neg"]))] = (int(r["in_pool"]), int(r["maxy"]), int(r["maxy_real"]), int(r["n_clusters_ge2"]))
    return out


class UF:
    def __init__(self):
        self.p = {}

    def f(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]; x = self.p[x]
        return x

    def u(self, a, b):
        a, b = self.f(a), self.f(b)
        if a != b:
            self.p[a] = b


def largest(uf, nodes):
    c = collections.Counter(uf.f(v) for v in nodes)
    return max(c.values()) if c else 0


def analyse(run, bench):
    label, cohort, kind, src, fa, d, s = run
    L, P, KO, C = A.load(run)
    Lf = E.read_lengths(fa)
    assert len(Lf) == len(L) and (Lf == L).all(), "read lengths differ from the FASTA"
    U = O.unique_reads(P)
    T = true_pairs(P, U, L)
    pool = read_keys(os.path.join(d, "pairwise_results.txt"))
    big = read_keys(os.path.join(RANK20, label, "s%d" % s, "pairwise_results.txt"))
    chk = dict(l.split() for l in open(os.path.join(RANK20, label, "s%d" % s, "check.txt")))
    complete_to = int(chk["complete_down_to_level"])
    B = len(pool)
    c = min(k[3] for k in pool)
    kt = key_table(label, s)
    sgn = {v: P[v][0][1] for v in U}
    pad = {k[:3] for k in pool if kt[k[:3]][0] == 1 and kt[k[:3]][2] < c}
    lv = collections.defaultdict(list)
    for k in big:
        lv[k[3]].append(k[:3])
    levels = sorted(lv.items(), reverse=True)
    kidx = {(int(KO["lo_k"][i]), int(KO["hi_k"][i]), int(KO["neg_k"][i])): i for i in range(len(KO["uk"]))}
    ck_s = np.searchsorted(C["ckey"], np.arange(len(KO["uk"])), side="left")
    ck_e = np.searchsorted(C["ckey"], np.arange(len(KO["uk"])), side="right")
    rows = []
    for th in THRESH:
        Tt = T[th]
        nT = len(Tt)
        pairs_all = {(k[0], k[1]) for k in big} | {(k[0], k[1]) for k in pool}
        cls = {pr: pair_class(pr, U, Tt) for pr in pairs_all}
        R = dict(cohort=cohort, set=label, seed=s, threshold=th, primary=th == "theta02", reads=len(L), reads_unique=len(U),
                 true_pairs=nT, true_pairs_opposite=sum(sgn[i] != sgn[j] for i, j in Tt), budget_keys=B, cutoff_level=c,
                 rank20_complete_down_to=complete_to)
        # as written
        wp = {(k[0], k[1]) for k in pool if cls[(k[0], k[1])] == "true"}
        occ = collections.Counter(cls[(k[0], k[1])] for k in pool)
        R["written_recall"] = len(wp) / nT if nT else np.nan
        for cc in ("true", "false", "unjudged"):
            R["written_keys_%s" % cc] = occ[cc]
            R["written_share_%s" % cc] = occ[cc] / B
        R["written_keys_false_overlapping"] = sum(cls[(k[0], k[1])] == "false" and (k[0], k[1]) in T["o0"] for k in pool)
        R["written_keys_false_nonoverlapping"] = occ["false"] - R["written_keys_false_overlapping"]
        R["written_keys_padding_only"] = len(pad)
        R["written_keys_padding_only_false"] = sum(cls[(k[0], k[1])] == "false" for k in pad)
        variants = {"original": lambda k: True,
                    "oracle": lambda k: cls[(k[0], k[1])] != "false",
                    "padding": lambda k: k not in pad}
        for name, el in variants.items():
            full, part, kk_, low = fill(levels, el, B)
            e_, b_, w_, oc = recall_stats(full, part, kk_, cls, Tt, max(nT, 1))
            R["%s_recall_exp" % name] = e_ if nT else np.nan
            R["%s_recall_best" % name] = b_ if nT else np.nan
            R["%s_recall_worst" % name] = w_ if nT else np.nan
            for cc in ("true", "false", "unjudged"):
                R["%s_keys_%s_exp" % (name, cc)] = oc[cc]
            R["%s_lowest_level" % name] = low
            R["%s_beyond_complete" % name] = bool(low is not None and low < complete_to)
        R["ceiling_recall"] = len({(k[0], k[1]) for k in big if cls[(k[0], k[1])] == "true"}) / nT if nT else np.nan
        R["oracle_gain_rel"] = R["oracle_recall_exp"] / R["original_recall_exp"] - 1 if R["original_recall_exp"] else np.nan
        R["oracle_gain_abs_pp"] = 100 * (R["oracle_recall_exp"] - R["original_recall_exp"])
        R["padding_gain_rel"] = R["padding_recall_exp"] / R["original_recall_exp"] - 1 if R["original_recall_exp"] else np.nan
        R["padding_gain_abs_pp"] = 100 * (R["padding_recall_exp"] - R["original_recall_exp"])
        # bridges (pool as written)
        uf = UF()
        nodes = set()
        for k in pool:
            pr = (k[0], k[1])
            nodes |= {k[0], k[1]}
            if cls[pr] == "true":
                uf.u(k[0], k[1])
        before = largest(uf, nodes)
        fpairs = {(k[0], k[1]) for k in pool if cls[(k[0], k[1])] == "false"}
        R["false_pairs_in_pool"] = len(fpairs)
        R["bridging_false_pairs"] = sum(uf.f(i) != uf.f(j) for i, j in fpairs)
        R["bridging_false_keys"] = sum(cls[(k[0], k[1])] == "false" and uf.f(k[0]) != uf.f(k[1]) for k in pool)
        for i, j in fpairs:
            uf.u(i, j)
        R["largest_component_true_only"] = before
        R["largest_component_with_false"] = largest(uf, nodes)
        # signal flags (C3, diagnostic)
        fl = collections.Counter()
        for k in pool:
            cc = cls[(k[0], k[1])]
            if cc == "unjudged":
                continue
            i = kidx.get(k[:3])
            amb = kt[k[:3]][3] >= 2
            nomaj = False
            if i is not None and ck_e[i] > ck_s[i]:
                nomaj = max(C["csize"][x] for x in range(ck_s[i], ck_e[i])) <= KO["nm_key"][i] / 2
            flagged = amb or nomaj or (k[:3] in pad)
            fl[(cc, flagged)] += 1
            fl[(cc, "amb")] += amb; fl[(cc, "nomaj")] += nomaj; fl[(cc, "pad")] += k[:3] in pad
        for cc in ("true", "false"):
            n = fl[(cc, True)] + fl[(cc, False)]
            R["flag_%s_keys" % cc] = n
            R["flag_%s_flagged" % cc] = fl[(cc, True)]
            R["flag_%s_rate" % cc] = fl[(cc, True)] / n if n else np.nan
            for f_ in ("amb", "nomaj", "pad"):
                R["flag_%s_%s" % (cc, f_)] = fl[(cc, f_)]
        R["C3_met"] = bool(R["flag_false_rate"] >= 0.5 and R["flag_true_rate"] < R["flag_false_rate"] / 2) if R["flag_false_keys"] else False
        # key-level locus class of true-pair keys (descriptive), primary only
        if th == "theta02":
            lc = collections.Counter()
            for k in pool:
                if cls[(k[0], k[1])] != "true":
                    continue
                i = kidx.get(k[:3])
                v = None if i is None else chosen_verdict(P, KO, C, i, ck_s, ck_e, k[0], k[1], -1 if k[2] else 1)
                lc["unknown" if v is None else ("correct" if v else "wrong")] += 1
            for x in ("correct", "wrong", "unknown"):
                R["true_keys_locus_%s" % x] = lc[x]
            # benchmark truth on the same pool
            if bench is not None:
                bp = {(k[0], k[1]) for k in pool} & bench
                R["bench_true_pairs"] = len(bench)
                R["bench_written_recall"] = len(bp) / len(bench) if bench else np.nan
                rt = {(k[0], k[1]) for k in pool if cls[(k[0], k[1])] == "true"}
                rf = {(k[0], k[1]) for k in pool if cls[(k[0], k[1])] == "false"}
                R["ref_true_pool_pairs"] = len(rt)
                R["ref_true_not_bench_same_strand"] = sum(pr not in bench and sgn[pr[0]] == sgn[pr[1]] for pr in rt)
                R["ref_true_not_bench_opposite_strand"] = sum(pr not in bench and sgn[pr[0]] != sgn[pr[1]] for pr in rt)
                R["ref_false_but_bench_true"] = len(rf & bench)
        rows.append(R)
    return rows


def main(a):
    rows = []
    bench_cache = {}
    for run in [r for r in S1.runs() if r[1] == a.only]:
        label, cohort, *_x, fa, _d, s = run
        bench = None
        if cohort in ("nctc", "malaria"):
            if label not in bench_cache:
                gt = SJS_GT % label if cohort == "nctc" else PF_GT
                bench_cache[label] = E.load_true_pairs(gt, E.read_lengths(fa))
            bench = bench_cache[label]
        rr = analyse(run, bench)
        rows += rr
        p = rr[0]
        print(label, s, "B", p["budget_keys"], "false share %.3f" % p["written_share_false"], "gain %.4f" % p["oracle_gain_rel"],
              "beyond", p["oracle_beyond_complete"], flush=True)
    os.makedirs(a.out, exist_ok=True)
    fn = os.path.join(a.out, "stage2_retrieval_%s.csv" % a.only)
    S3.write_rows(fn, rows)
    print("wrote", fn)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", required=True, choices=["nctc", "sim", "ecoli", "malaria"])
    ap.add_argument("--out", default=RES)
    main(ap.parse_args())
