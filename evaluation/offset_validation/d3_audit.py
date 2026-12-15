"""D3 audit (PLAN_offset_validation.md, Addendum 6). Diagnostic only.

  python3 d3_audit.py synthetic                       # item 4: conventions on 5 reads with known coordinates
  python3 d3_audit.py strata  --out DIR [--only SET]  # item 2: same sampled D3 paths, split by edge support (gap 500)
  python3 d3_audit.py trace   --out DIR               # item 3: sim_NCTC74 seed 1, worst and random 5-edge paths
  python3 d3_audit.py parity  --out DIR               # item 5: error-free 3-true triangles with a parity failure

Paths are regenerated with the code of step3_ref.analyse_ref_run (same seed, same order); the pooled numbers are checked
against the committed tables before anything is split.
"""
import argparse, csv, os, random, sys
from fractions import Fraction
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
import ovlib as O  # noqa: E402
import step3_ref as S3  # noqa: E402

OV = "/home/claude/ov"
SJS = "/home/claude/tavorb/spectral_jaccard_similarity"
RES = os.path.join(HERE, "..", "results", "offset_validation")
G = 500
ECOLI = ["ecoli_hifi_w1", "ecoli_hifi_w2", "ecoli_hifi_w3", "ecoli_ont_w1", "ecoli_ont_w2", "ecoli_ont_w3"]


# ----------------------------------------------------------------------------------------------- item 4
def synthetic():
    """Five reads with known coordinates; labels by brute force from the coordinates; exact composition along all paths."""
    rng = np.random.default_rng(7)
    reads = []  # (start, length, sigma) on one contig
    for _ in range(5):
        Lr = int(rng.integers(800, 3000)); st = int(rng.integers(0, 6000)); sg = int(rng.choice([1, -1]))
        reads.append((st, Lr, sg))

    def gpos(r, x):
        st, Lr, sg = reads[r]
        return st + x if sg == 1 else st + Lr - 1 - x

    def xpos(r, Gp):
        st, Lr, sg = reads[r]
        return Gp - st if sg == 1 else st + Lr - 1 - Gp

    def u(r, x):  # midpoint coordinate (bp), as Fraction
        return Fraction(2 * x - (reads[r][1] - 1), 2)

    def brute(p, q):
        """(a, b) with u_q = a u_p + b, from two base positions of p mapped through the genome (no overlap needed)."""
        x0, x1 = 0, reads[p][1] - 1
        y0, y1 = xpos(q, gpos(p, x0)), xpos(q, gpos(p, x1))
        a = (u(q, y1) - u(q, y0)) / (u(p, x1) - u(p, x0))
        assert a in (1, -1)
        return int(a), u(q, y0) - a * u(p, x0)

    # the pipeline's own label formula, through truth_labels (anchored), with c2 as placements_from_tsv makes it
    L = np.array([r[1] for r in reads])
    P = {i: [("c", sg, (st + st + Lr - 1) - sg * (Lr - 1), st, st + Lr, True, 60, 1.0, None)] for i, (st, Lr, sg) in enumerate(reads)}
    bad = 0
    for p in range(5):
        for q in range(p + 1, 5):
            a, b2 = O.truth_labels(P, L, p, q, require_overlap=False)[0]
            ba, bb = brute(p, q)
            bad += (a != ba) or (Fraction(b2, 2) != bb)
    import itertools
    nbad = 0; npath = 0
    for path in itertools.permutations(range(5)):
        for k in range(2, 6):
            pth = path[:k]
            lab = (1, Fraction(0))
            for v, w in zip(pth[:-1], pth[1:]):
                e = brute(v, w)
                lab = (lab[0] * e[0], e[0] * lab[1] + e[1])
            npath += 1
            nbad += lab != brute(pth[0], pth[-1])
    # inverse convention used by D3: (a, b) for lo->hi gives (a, -a b) for hi->lo
    inv_bad = sum(brute(q, p) != (brute(p, q)[0], -brute(p, q)[0] * brute(p, q)[1]) for p in range(5) for q in range(5) if p != q)
    print("reads (start, length, strand):", reads)
    print("truth_labels formula vs brute force: %d of 10 pairs disagree" % bad)
    print("inverse convention: %d of 20 ordered pairs disagree" % inv_bad)
    print("exact composition along paths of 1-4 edges: %d of %d disagree with the direct label" % (nbad, npath))


# ----------------------------------------------------------------------------------------------- loading
def runs():
    """(set label, kind, placement source, read fasta, run dir, seed) for every analysed run."""
    out = []
    av = [r["dataset"] for r in csv.DictReader(open(os.path.join(OV, "step2", "gate.tsv")), delimiter="\t") if r["status"] == "available"]
    for ds in av:
        for s in (1, 2, 3):
            out.append((ds, "nctc", "paf", os.path.join(OV, "step2", "maps", ds + ".paf.gz"),
                        os.path.join(SJS, "filtered_fasta", ds + "_reads.fasta"), os.path.join(OV, "nctc", ds, "s%d" % s), s))
    for ds in av:
        dd = os.path.join(OV, "sim", ds)
        for s in (1, 2, 3):
            out.append(("sim_" + ds, "sim", "tsv", os.path.join(dd, "reads.tsv"), os.path.join(dd, "reads.fasta"), os.path.join(dd, "s%d" % s), s))
    eco = "/mnt/user-data/uploads/lexichash/real_reads_out"
    for nm in ECOLI:
        for s in (1, 2, 3):
            out.append((nm, "ecoli", "tsv", os.path.join(eco, nm + "_reads.tsv"), os.path.join(eco, nm + "_reads.fasta"),
                        os.path.join(OV, "sets", nm, "s%d" % s), s))
    for s in (1, 2, 3):
        out.append(("pfalciparum", "malaria", "paf", os.path.join(OV, "malaria", "pf.paf.gz"), "/home/claude/b45/pf_reads.fasta",
                    os.path.join(OV, "sets", "pfalciparum", "s%d" % s), s))
    return out


def load(run):
    label, cohort, kind, src, fa, d, s = run
    L = np.fromfile(os.path.join(d, "len.bin"), np.int32).astype(np.int64)
    P, _ = S3.placements_for(kind, src, fa, L)
    KO = O.key_offsets(d)
    C = O.clusters(KO, G)
    return L, P, KO, C


def _sup(P, v, w):
    """Edge support (Addendum 6 item 1): unique placements on one contig whose intervals overlap by > 0 bp."""
    (c1, _s1, _x1, a1, b1, *_), (c2, _s2, _x2, a2, b2, *_) = P[v][0], P[w][0]
    return c1 == c2 and min(b1, b2) - max(a1, a2) > 0


# ----------------------------------------------------------------------------------------------- the D3 loop (copied)
def d3_paths(L, P, KO, C):
    """Exactly the D3 block of step3_ref.analyse_ref_run at one gap; yields one record per kept path."""
    U = O.unique_reads(P)
    has_cigar = any(pl[8] is not None for v in P.values() for pl in v)
    ck_start = np.searchsorted(C["ckey"], np.arange(len(KO["uk"])), side="left")
    u = lambda x, Lq: 2 * int(x) - (int(Lq) - 1)
    edge, _two = O.single_cluster_edges(KO, C)
    _tris, adj = O.triangles(edge)
    nodes = [v for v in adj if v in U]
    nb = {v: [w for w in adj[v] if w in U] for v in nodes}
    nodes = [v for v in nodes if nb[v]]
    rng = random.Random(1)
    for ell in (2, 3, 4, 5):
        got, tries = 0, 0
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
                continue
            got += 1
            lab_ = (1, 0.0)
            for v, w in zip(path[:-1], path[1:]):
                if v < w:
                    e = edge[(v, w)][:2]
                else:
                    a_, b_ = edge[(w, v)][:2]
                    e = (a_, -a_ * b_)
                lab_ = O.compose(lab_, e)
            lab = O.truth_labels(P, L, min(p0, pl), max(p0, pl), require_overlap=False)
            lh = lab_ if p0 < pl else (lab_[0], -lab_[0] * lab_[1])
            ta, tb = lab[0][0], lab[0][1] / 2.0
            rec = dict(ell=ell, path=list(path), n_unsup=sum(not _sup(P, v, w) for v, w in zip(path[:-1], path[1:])),
                       anchor_parity=lh[0] != ta, anchor_err=None if lh[0] != ta else abs(lh[1] - tb),
                       cigar=None, cigar_err=None, composed=lab_, truth=(ta, tb), lh=lh)
            if has_cigar:
                v0, w0 = path[0], path[1]
                kk = edge[(min(v0, w0), max(v0, w0))][3]
                cell = S3.rep_cell(KO, C, kk, ck_start[kk])
                x0 = KO["x_lo"][cell] if v0 < w0 else KO["x_hi"][cell]
                G0 = O.genome_of(P[p0][0][8], int(x0))
                xt = None if G0 is None else O.read_of(P[pl][0][8], G0)
                if xt is None:
                    rec["cigar"] = "uncovered"
                else:
                    sig = P[p0][0][1] * P[pl][0][1]
                    if lab_[0] != sig:
                        rec["cigar"] = "parity"
                    else:
                        rec["cigar"] = "ok"
                        rec["cigar_err"] = abs(lab_[0] * (u(x0, L[p0]) / 2.0) + lab_[1] - u(xt, L[pl]) / 2.0)
            yield rec, edge


def pct(x, q):
    return float(np.percentile(x, q)) if len(x) else np.nan


def strata(a):
    """Item 2: per run, per path length, stats split by edge support; plus a check against the committed pooled table."""
    ref = {}
    for fn in ("step3_nctc_per_dataset_seed_gap.csv", "step4_sim_step3metrics.csv", "step4_ecoli_step3metrics.csv",
               "step5_malaria_step3metrics.csv"):
        for r in csv.DictReader(open(os.path.join(RES, fn))):
            if r["gap"] == str(G):
                ref[(r["set"], int(r["seed"]))] = r
    rows = []
    todo = [r for r in runs() if not a.only or r[0] == a.only or r[1] == a.only]
    for run in todo:
        label, cohort, *_x, s = run
        L, P, KO, C = load(run)
        recs = [r for r, _e in d3_paths(L, P, KO, C)]
        R0 = ref[(label, s)]
        for ell in (2, 3, 4, 5):
            rr = [r for r in recs if r["ell"] == ell]
            pooled = [r["anchor_err"] for r in rr if r["anchor_err"] is not None]
            chk = pct(pooled, 90); orig = float(R0["D3_anchor_len%d_err_p90_bp" % ell])
            same = (np.isnan(chk) and np.isnan(orig)) or abs(chk - orig) < 1e-6 * max(1, abs(orig))
            row = dict(cohort=cohort, set=label, seed=s, gap=G, ell=ell, paths=len(rr), check_pooled_anchor_p90_matches=same)
            for name, sel in (("all_supported", lambda r: r["n_unsup"] == 0), ("some_unsupported", lambda r: r["n_unsup"] > 0)):
                sub = [r for r in rr if sel(r)]
                ae = np.array([r["anchor_err"] for r in sub if r["anchor_err"] is not None])
                row[name + "_paths"] = len(sub)
                row[name + "_anchor_parity_err"] = sum(r["anchor_parity"] for r in sub)
                row[name + "_anchor_err_p50_bp"] = pct(ae, 50)
                row[name + "_anchor_err_p90_bp"] = pct(ae, 90)
                row[name + "_anchor_share_gt_g"] = float((ae > G).mean()) if len(ae) else np.nan
                ce = np.array([r["cigar_err"] for r in sub if r["cigar_err"] is not None])
                row[name + "_cigar_judged"] = len(ce)
                row[name + "_cigar_uncovered"] = sum(r["cigar"] == "uncovered" for r in sub)
                row[name + "_cigar_err_p50_bp"] = pct(ce, 50)
                row[name + "_cigar_err_p90_bp"] = pct(ce, 90)
                row[name + "_cigar_share_gt_g"] = float((ce > G).mean()) if len(ce) else np.nan
            rows.append(row)
        print(label, s, "checks:", [r["check_pooled_anchor_p90_matches"] for r in rows[-4:]], flush=True)
    os.makedirs(a.out, exist_ok=True)
    fn = os.path.join(a.out, "d3_audit_by_edge_support%s.csv" % ("_" + a.only if a.only else ""))
    S3.write_rows(fn, rows)
    print("wrote", fn)


def trace(a):
    """Item 3: sim_NCTC74 seed 1 - five worst and five random 5-edge paths, recomputed by hand in exact fractions."""
    run = [r for r in runs() if r[0] == "sim_NCTC74" and r[6] == 1][0]
    L, P, KO, C = load(run)
    recs, edge = [], None
    for r, e in d3_paths(L, P, KO, C):
        edge = e
        if r["ell"] == 5:
            recs.append(r)
    judged = [r for r in recs if r["anchor_err"] is not None]
    worst = sorted(judged, key=lambda r: -r["anchor_err"])[:5]
    rnd = random.Random(2).sample(judged, 5)
    lines = ["# D3 trace: sim_NCTC74, seed 1, gap 500 bp, five-edge paths (Addendum 6 item 3)", "",
             "Reads: index, contig, strand, start, end (0-based, end exclusive, forward strand), length.",
             "Edges: lower->higher label (a, b) in midpoint coordinates (bp), so u_hi = a*u_lo + b; reversed when walked hi->lo",
             "as (a, -a*b). 'support' = the two placements overlap on the contig. Hand composition in exact fractions;",
             "true label from the simulated coordinates: b_true = a*(L_lo-1)/2 - (L_hi-1)/2 + s_hi*(c_lo - c_hi)/2.", ""]
    for title, sel in (("Five worst paths", worst), ("Five random paths (random.Random(2))", rnd)):
        lines.append("## " + title)
        for r in sel:
            pth = r["path"]
            lines.append("")
            lines.append("Path " + " -> ".join(str(v) for v in pth))
            lines.append("| read | contig | strand | start | end | length |")
            lines.append("|---|---|---|---|---|---|")
            for v in pth:
                ct, sg, c2, ts, te = P[v][0][:5]
                lines.append("| %d | %s | %s | %d | %d | %d |" % (v, ct, "+" if sg == 1 else "-", ts, te, L[v]))
            lines.append("")
            lines.append("| edge | key a | key b (bp) | span (bp) | pool key | support | true b (bp) if overlapping, else genome-distance label |")
            lines.append("|---|---|---|---|---|---|---|")
            lab = (1, Fraction(0))
            for v, w in zip(pth[:-1], pth[1:]):
                lo, hi = min(v, w), max(v, w)
                ea, eb, span, kk = edge[(lo, hi)]
                tl = O.truth_labels(P, L, lo, hi, require_overlap=False)[0]
                lines.append("| %d-%d | %+d | %s | %s | %d | %s | %s |" % (lo, hi, ea, eb, span, kk, "yes" if _sup(P, v, w) else "**no**",
                                                                        "%+d, %s" % (tl[0], Fraction(tl[1], 2))))
                fb = Fraction(eb).limit_denominator(2)
                e = (ea, fb) if v < w else (ea, -ea * fb)
                lab = (lab[0] * e[0], e[0] * lab[1] + e[1])
            p0, pl = pth[0], pth[-1]
            hand = lab if p0 < pl else (lab[0], -lab[0] * lab[1])
            lines.append("")
            lines.append("Composed by hand (%d->%d, as lower->higher): a = %+d, b = %s bp; pipeline: a = %+d, b = %s bp. "
                         "Truth: a = %+d, b = %s bp. |error| = %s bp (pipeline %s)." % (
                             min(p0, pl), max(p0, pl), hand[0], hand[1], r["lh"][0], r["lh"][1], r["truth"][0], r["truth"][1],
                             abs(hand[1] - Fraction(r["truth"][1]).limit_denominator(2)), r["anchor_err"]))
    os.makedirs(a.out, exist_ok=True)
    fn = os.path.join(a.out, "d3_trace_sim_NCTC74_s1.md")
    open(fn, "w").write("\n".join(lines) + "\n")
    print("wrote", fn)


def parity(a):
    """Item 5: error-free 3-true triangles whose strand labels do not multiply to the direct one."""
    rows = []
    for run in [r for r in runs() if r[1] == "sim"]:
        label, *_x, s = run
        L, P, KO, C = load(run)
        edge, _two = O.single_cluster_edges(KO, C)
        tris, _adj = O.triangles(edge)
        for x, y, z in tris:
            if not (_sup(P, x, y) and _sup(P, y, z) and _sup(P, x, z)):
                continue
            ca = edge[(x, y)][0] * edge[(y, z)][0]
            if ca == edge[(x, z)][0]:
                continue
            row = dict(set=label, seed=s, x=x, y=y, z=z)
            for nm, (p, q) in (("exy", (x, y)), ("eyz", (y, z)), ("exz", (x, z))):
                ta = P[p][0][1] * P[q][0][1]
                ea, eb, span, kk = edge[(p, q)]
                tb = O.truth_labels(P, L, p, q, require_overlap=False)[0][1] / 2.0
                row[nm] = \
                    "key a=%+d b=%.1f | true a=%+d b=%.1f | overlap %d bp" % (
                        ea, eb, ta, tb, min(P[p][0][4], P[q][0][4]) - max(P[p][0][3], P[q][0][3]))
            rows.append(row)
        print(label, s, len(rows), flush=True)
    os.makedirs(a.out, exist_ok=True)
    fn = os.path.join(a.out, "d3_audit_sim_parity_triangles.csv")
    S3.write_rows(fn, rows)
    print("wrote", fn, len(rows))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["synthetic", "strata", "trace", "parity"])
    ap.add_argument("--out", default=RES)
    ap.add_argument("--only")
    a = ap.parse_args()
    {"synthetic": lambda a: synthetic(), "strata": strata, "trace": trace, "parity": parity}[a.cmd](a)
