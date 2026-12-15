"""Stage 1 of PLAN_edge_truth_and_retrieval.md: per-edge location truth, and D1/D2/D3 re-split on the same samples.

  python3 stage1_edges.py run --only {nctc,sim,ecoli,malaria} [--out DIR]
  python3 stage1_edges.py parity [--out DIR]     # the 61 error-free parity triangles of the D3 audit, under the edge verdict

Edge = single-cluster pool edge (ovlib.single_cluster_edges), as in D1-D3. Category, from the representative cell of its
cluster (the cell nearest the cluster median, step3_ref.rep_cell):
  unknown            a read is not uniquely placed, or a matched base is outside the read's aligned blocks
  non_overlapping    placements do not overlap (Addendum 6)
  locus_correct      both matched bases at the same genome position (within 500 bp), same contig, strand relation = key a
  wrong_location     placements overlap, but the matched bases are not at the same position
Genome position: CIGAR for NCTC, malaria and E. coli (PAF from minimap2, Amendment A1); exact simulated coordinates for the
error-free simulations. Same triangles and the same sampled D2/D3 paths as the committed tables (checked per run).
"""
import argparse, csv, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
import ovlib as O  # noqa: E402
import step3_ref as S3  # noqa: E402
import d3_audit as A  # noqa: E402

G = 500
RES = A.RES
ECOLI_MAPS = "/home/claude/ov/ecoli_maps"
CATS = ("locus_correct", "wrong_location", "non_overlapping", "unknown")


def runs():
    out = []
    for r in A.runs():
        if r[1] == "ecoli":  # Amendment A1: CIGAR placements from the new minimap2 maps
            r = (r[0], r[1], "paf", os.path.join(ECOLI_MAPS, r[0] + ".paf.gz"), r[4], r[5], r[6])
        out.append(r)
    return out


def gpos_linear(pl, x):
    """Exact genome position of read base x from simulated coordinates (no indels)."""
    _ct, sg, _c2, ts, te = pl[:5]
    return ts + int(x) if sg == 1 else te - 1 - int(x)


class Verdict:
    def __init__(self, P, KO, C, edge):
        self.P, self.KO, self.C, self.edge = P, KO, C, edge
        self.U = O.unique_reads(P)
        self.ck = np.searchsorted(C["ckey"], np.arange(len(KO["uk"])), side="left")
        self.cache = {}

    def __call__(self, v, w):
        lo, hi = min(v, w), max(v, w)
        if (lo, hi) in self.cache:
            return self.cache[(lo, hi)]
        a, _b, _span, kk = self.edge[(lo, hi)]
        P = self.P
        if lo not in self.U or hi not in self.U:
            res = "unknown"
        elif not A._sup(P, lo, hi):
            res = "non_overlapping"
        else:
            cell = S3.rep_cell(self.KO, self.C, kk, self.ck[kk])
            xl, xh = self.KO["x_lo"][cell], self.KO["x_hi"][cell]
            pl, ph = P[lo][0], P[hi][0]
            if pl[8] is not None and ph[8] is not None:
                Gl, Gh = O.genome_of(pl[8], int(xl)), O.genome_of(ph[8], int(xh))
            else:
                Gl, Gh = gpos_linear(pl, xl), gpos_linear(ph, xh)
            if Gl is None or Gh is None:
                res = "unknown"
            else:
                ok = pl[0] == ph[0] and pl[1] * ph[1] == a and abs(Gl - Gh) <= G
                res = "locus_correct" if ok else "wrong_location"
        self.cache[(lo, hi)] = res
        return res


def stats(R, pre, arr):
    arr = np.asarray(arr, float)
    R[pre + "_n"] = len(arr)
    R[pre + "_p50_bp"] = A.pct(arr, 50)
    R[pre + "_p90_bp"] = A.pct(arr, 90)
    R[pre + "_share_gt_g"] = float((arr > G).mean()) if len(arr) else np.nan


def analyse(run, ref1, ref3):
    label, cohort, kind, src, fa, d, s = run
    L, P, KO, C = A.load((label, cohort, kind, src, fa, d, s))
    edge, _two = O.single_cluster_edges(KO, C)
    V = Verdict(P, KO, C, edge)
    U = V.U
    has_cigar = any(pl[8] is not None for v in P.values() for pl in v)
    R = dict(cohort=cohort, set=label, seed=s, gap=G, truth="cigar" if has_cigar else "exact")
    cat = [V(x, y) for (x, y) in edge]
    R["edges"] = len(edge)
    for c in CATS:
        R["edges_" + c] = cat.count(c)
        R["edges_share_" + c] = cat.count(c) / max(1, len(cat))
    judged = R["edges_locus_correct"] + R["edges_wrong_location"] + R["edges_non_overlapping"]
    R["edges_judged_share_locus_correct"] = R["edges_locus_correct"] / judged if judged else np.nan

    # ---- D1: all triangles of single-cluster edges, split by every edge locus-correct
    tris, _adj = O.triangles(edge)
    par_all = []
    acc = {"lc": [[], 0, 0], "overlap_not_lc": [[], 0, 0]}
    for x, y, z in tris:
        e1, e2, e3 = edge[(x, y)], edge[(y, z)], edge[(x, z)]
        par = e1[0] * e2[0] == e3[0]
        par_all.append(par)
        vs = (V(x, y), V(y, z), V(x, z))
        if all(v == "locus_correct" for v in vs):
            k = "lc"
        elif all(v in ("locus_correct", "wrong_location") for v in vs):
            k = "overlap_not_lc"
        else:
            continue
        acc[k][1] += 1
        if not par:
            acc[k][2] += 1
        else:
            acc[k][0].append(abs(e2[0] * e1[1] + e2[1] - e3[1]))
    R["D1_triangles"] = len(tris)
    R["D1_parity_fail_share"] = float(1 - np.mean(par_all)) if par_all else np.nan
    if ref1 is not None:
        R["check_D1"] = (int(ref1["D1_triangles"]) == len(tris) and
                         abs(float(ref1["D1_parity_fail_share"]) - R["D1_parity_fail_share"]) < 1e-9) if par_all else True
    for k, (disc, n, pf) in acc.items():
        R["D1_%s_triangles" % k] = n
        R["D1_%s_parity_fail" % k] = pf
        stats(R, "D1_%s_closure" % k, disc)

    # ---- D2: same loop as step3_ref, triangles of uniquely placed reads, split by every edge locus-correct
    ck = V.ck
    d2 = {"all": [], "lc": [], "not_lc": []}
    d2par = {"all": 0, "lc": 0, "not_lc": 0}
    n_u = 0
    for x, y, z in tris:
        if not (x in U and y in U and z in U):
            continue
        n_u += 1
        ca, cb = O.compose(edge[(x, y)][:2], edge[(y, z)][:2])
        if has_cigar:
            kk = edge[(x, z)][3]
            cell = S3.rep_cell(KO, C, kk, ck[kk])
            lab = O.local_truth(P, L, x, z, KO["x_lo"][cell])
        else:
            lab = O.truth_labels(P, L, x, z, require_overlap=True)
        if not lab:
            continue
        ta, tb = lab[0][0], lab[0][1] / 2.0
        k = "lc" if all(V(p, q) == "locus_correct" for p, q in ((x, y), (y, z), (x, z))) else "not_lc"
        for kk_ in ("all", k):
            if ca != ta:
                d2par[kk_] += 1
            else:
                d2[kk_].append(abs(cb - tb))
    R["D2_triangles_unique"] = n_u
    if ref3 is not None:
        tr = "cigar" if has_cigar else "anchor"
        orig = float(ref3["D2_%s_composed_err_p90_bp" % tr])
        mine = A.pct(d2["all"], 90)
        R["check_D2"] = int(ref3["D2_triangles_unique"]) == n_u and ((np.isnan(orig) and np.isnan(mine)) or abs(orig - mine) < 1e-6)
    for k in ("lc", "not_lc"):
        R["D2_%s_parity_err" % k] = d2par[k]
        stats(R, "D2_%s_composed_err" % k, d2[k])

    # ---- D3: the audited path sampler (same seed, same order), split by every edge locus-correct
    recs = {ell: [] for ell in (2, 3, 4, 5)}
    for rec, _e in A.d3_paths(L, P, KO, C):
        recs[rec["ell"]].append(rec)
    for ell, rr in recs.items():
        if ref3 is not None:
            orig = float(ref3["D3_anchor_len%d_err_p90_bp" % ell])
            mine = A.pct([r["anchor_err"] for r in rr if r["anchor_err"] is not None], 90)
            R["check_D3_len%d" % ell] = (np.isnan(orig) and np.isnan(mine)) or abs(orig - mine) < 1e-6 * max(1, abs(orig))
        lc = [r for r in rr if all(V(v, w) == "locus_correct" for v, w in zip(r["path"][:-1], r["path"][1:]))]
        R["D3_len%d_paths" % ell] = len(rr)
        R["D3_len%d_lc_paths" % ell] = len(lc)
        if has_cigar:
            R["D3_len%d_lc_uncovered" % ell] = sum(r["cigar"] == "uncovered" for r in lc)
            R["D3_len%d_lc_parity" % ell] = sum(r["cigar"] == "parity" for r in lc)
            stats(R, "D3_len%d_lc_err" % ell, [r["cigar_err"] for r in lc if r["cigar_err"] is not None])
        else:
            R["D3_len%d_lc_parity" % ell] = sum(r["anchor_parity"] for r in lc)
            stats(R, "D3_len%d_lc_err" % ell, [r["anchor_err"] for r in lc if r["anchor_err"] is not None])
    return R


def refs(fn):
    out = {}
    p = os.path.join(RES, fn)
    if os.path.exists(p):
        for r in csv.DictReader(open(p)):
            if r["gap"] == str(G):
                out[(r.get("set") or r.get("dataset"), int(r["seed"]))] = r
    return out


def run(a):
    r1 = {"nctc": "step1_per_dataset_seed_gap.csv", "sim": "step4_sim_step1metrics.csv", "ecoli": "step4_ecoli_step1metrics.csv",
          "malaria": "step5_malaria_step1metrics.csv"}[a.only]
    r3 = {"nctc": "step3_nctc_per_dataset_seed_gap.csv", "sim": "step4_sim_step3metrics.csv", "ecoli": None,
          "malaria": "step5_malaria_step3metrics.csv"}[a.only]  # E. coli now uses new CIGAR placements: no D2/D3 check
    R1, R3 = refs(r1), (refs(r3) if r3 else {})
    rows = []
    for run_ in [r for r in runs() if r[1] == a.only]:
        key1 = (run_[0][4:] if run_[1] == "sim" and (run_[0][4:], run_[6]) in R1 else run_[0], run_[6])
        ref1 = R1.get((run_[0], run_[6])) or R1.get(key1)
        R = analyse(run_, ref1, R3.get((run_[0], run_[6])))
        rows.append(R)
        print(run_[0], run_[6], {k: v for k, v in R.items() if k.startswith("check")}, "lc share", round(R["edges_judged_share_locus_correct"], 3), flush=True)
    os.makedirs(a.out, exist_ok=True)
    fn = os.path.join(a.out, "stage1_edges_%s.csv" % a.only)
    S3.write_rows(fn, rows)
    print("wrote", fn)


def parity(a):
    rows = list(csv.DictReader(open(os.path.join(RES, "d3_audit_sim_parity_triangles.csv"))))
    out = []
    cache = {}
    for r in rows:
        key = (r["set"], int(r["seed"]))
        if key not in cache:
            run_ = [x for x in runs() if x[0] == key[0] and x[6] == key[1]][0]
            L, P, KO, C = A.load(run_)
            edge, _ = O.single_cluster_edges(KO, C)
            cache[key] = Verdict(P, KO, C, edge)
        V = cache[key]
        x, y, z = int(r["x"]), int(r["y"]), int(r["z"])
        out.append(dict(set=key[0], seed=key[1], x=x, y=y, z=z, v_xy=V(x, y), v_yz=V(y, z), v_xz=V(x, z)))
    fn = os.path.join(a.out, "stage1_sim_parity_triangles.csv")
    S3.write_rows(fn, out)
    import collections
    print("triangles", len(out), "with >=1 edge not locus-correct:",
          sum(any(o[k] != "locus_correct" for k in ("v_xy", "v_yz", "v_xz")) for o in out),
          collections.Counter(v for o in out for v in (o["v_xy"], o["v_yz"], o["v_xz"])))
    print("wrote", fn)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "parity"])
    ap.add_argument("--only", choices=["nctc", "sim", "ecoli", "malaria"])
    ap.add_argument("--out", default=RES)
    a = ap.parse_args()
    {"run": run, "parity": parity}[a.cmd](a)
