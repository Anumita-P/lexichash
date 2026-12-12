#!/usr/bin/env python3
"""Batch 45: retrieval workload of exact score-aware candidate retrieval, measured on existing data sets (no method change).

For one data set: sketches of mask seed 1 (500 masks, max_k 32, min_k 14) from the same C++ binary and settings as the stored
runs (regenerated, because sketch files were not kept; checked against the stored seed-1 all-pairs AUPRC), then, for every
strand-labelled read pair (key), its per-mask grade (strand-aware maximum over the two row pairings when reverse complements
are on) and six scores, computed by keyscore.c. From these and the prefix trees this script reports, per level d = 32..14:

  D(d)  distinct keys with max-y >= d             (what exact retrieval must score)
  K(d)  (key, mask) incidences with grade >= d     (one per key and mask: across-mask repeats = K - D)
  E(d)  row-pair emissions with y >= d             (one per row pair and mask: reverse-complement pairing repeats = E - K)
  U(d)  sum over masks, levels e >= d and groups at e of C(g, 2), self reverse-complement pairs included
        (what the current code visits as unordered pairs; within-mask nesting repeats = U - Etree)
  Etree(d) sum over masks and depth-d groups of C(g, 2) (= E(d) + self reverse-complement row pairs)

and, for each score f, the threshold-algorithm stop: the highest level d with |D(d)| >= T and T-th best score in D(d) >=
f(d-1, ..., d-1), where T = 5 n keys. If no level >= min_k qualifies, the end-of-run certificate fails (only exactness among
grouped pairs holds). Per-mask operation counts E_m(d) are cost proxies, not timings. Groups at the composition level are
classified by the share of true keys among their pairs and by low complexity of their shared prefix (decoded bases).

  python3 evaluation/retrieval_workload.py --bin LH --keyscore keyscore --fasta R.fasta --gt G.txt --name X --rc 0|1 \
      --stored STORED.csv --stored-setting no_rc|rc_strand_aware --kind CLR --out DIR
"""
import argparse
import json
import math
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lh_eval as E  # noqa: E402

M, MAX_K, MIN_K, SEED, ALPHA = 500, 32, 14, 1, 5
SCORES = ["maxy", "expdecay_0.1_top100", "meantop_100", "expdecay_0.02_all", "count_ge_14", "lik"]
STORED_KEYS = {"maxy": ("maxy", ""), "expdecay_0.1_top100": ("expdecay", "decay=0.1,top_k=100"),
               "meantop_100": ("meantop", "top_k=100"), "expdecay_0.02_all": ("expdecay", "decay=0.02,top_k=all"),
               "count_ge_14": ("count_ge", "t=14"), "lik": ("lik", "")}
BASES = "ATGC"  # codes A0 T1 G2 C3


def f_const(score, v):
    """Score of a key whose 500 grades all equal v (the threshold value)."""
    if score in ("maxy", "meantop_100"):
        return float(v)
    if score == "expdecay_0.1_top100":
        return v * sum(0.9 ** r for r in range(100))
    if score == "expdecay_0.02_all":
        return v * sum(0.98 ** r for r in range(M))
    if score == "count_ge_14":
        return float(M if v >= MIN_K else 0)
    if score == "lik":
        return M * 4.0 ** max(0, v - MIN_K)
    raise KeyError(score)


def low_complexity(seq):
    if not seq:
        return False
    frac = max(seq.count(b) for b in BASES) / len(seq)
    at = (seq.count("A") + seq.count("T")) / len(seq)
    if frac >= 0.75 or at >= 0.9 or at <= 0.1:
        return True
    for p in (1, 2, 3):
        if len(seq) > p and sum(seq[i] == seq[i - p] for i in range(p, len(seq))) / (len(seq) - p) >= 0.8:
            return True
    return False


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bin", required=True)
    ap.add_argument("--keyscore", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--gt", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--kind", required=True)
    ap.add_argument("--rc", type=int, required=True)
    ap.add_argument("--stored", default=None)
    ap.add_argument("--stored-setting", default=None)
    ap.add_argument("--out", required=True)
    ap.add_argument("--keep", default=None, help="folder to keep the per-key binary (large)")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    lens = np.array(E.read_lengths(a.fasta))
    n = len(lens)
    T = int(n * ALPHA)
    ns = 2 if a.rc else 1
    with tempfile.TemporaryDirectory() as wd:
        mf = os.path.join(wd, "masks.txt")
        cmd = [a.bin, "--out", wd, "--fasta", a.fasta, "--n_hash", str(M), "--alpha", str(ALPHA), "--n_cpu", "2",
               "--max_k", str(MAX_K), "--min_k", str(MIN_K), "--seed", str(SEED), "--mask_file", mf]
        if not a.rc:
            cmd.append("--no_rc")
        subprocess.run(cmd, check=True, capture_output=True)
        masks = np.array([[int(c) for c in line.strip()] for line in open(mf) if line.strip()])
        rows = []
        for line in open(os.path.join(wd, "sketches.txt")):
            rows.append(np.array(line.split(":", 1)[1].split(), dtype=np.uint64))
        S = np.vstack(rows)
        assert S.shape == (ns * n, M), S.shape
        pre = os.path.join(a.keep or wd, a.name)
        subprocess.run([a.keyscore, os.path.join(wd, "sketches.txt"), str(n), str(a.rc), str(M), pre], check=True)
        keys = np.fromfile(pre + "_keys.bin", dtype=np.float32).reshape(-1, 6)
        agg = np.loadtxt(pre + "_agg.txt", skiprows=1, dtype=np.int64)
        Em = np.fromfile(pre + "_emask.bin", dtype=np.uint64).reshape(M, 33).astype(np.int64)
    npairs = n * (n - 1) // 2
    assert keys.shape[0] == npairs * ns
    maxy = keys[:, 0].astype(np.int64)
    sc = {s: keys[:, i] for i, s in enumerate(SCORES)}

    # truth: unordered pairs (evaluation) and strand keys
    true_pairs = E.load_true_pairs(a.gt, lens.tolist(), E.THETA)
    y_true = E.true_pair_labels(true_pairs, n)
    strand = {}
    for line in open(a.gt):
        p = line.split()
        if len(p) < 3:
            continue
        i, j = int(p[0]), int(p[1])
        if i == j:
            continue
        key = (min(i, j), max(i, j))
        if key in true_pairs:
            strand[key] = (p[3] if len(p) > 3 else "+")
    key_ovl = np.zeros(npairs * ns, dtype=bool)
    for line in open(a.gt):
        p = line.split()
        if len(p) < 3:
            continue
        i, j = int(p[0]), int(p[1])
        if i == j or float(p[2]) <= 0:
            continue
        lo_, hi_ = min(i, j), max(i, j)
        key_ovl[E.pair_index(lo_, hi_, n) * ns + (1 if (len(p) > 3 and p[3] == "-" and ns == 2) else 0)] = True
    key_true = np.zeros(npairs * ns, dtype=bool)
    for (i, j), s in strand.items():
        idx = E.pair_index(i, j, n) * ns + (1 if (s == "-" and ns == 2) else 0)
        key_true[idx] = True

    # reproducibility check against the stored seed-1 all-pairs rows
    check = {}
    if a.stored and os.path.exists(a.stored):
        import pandas as pd
        st = pd.read_csv(a.stored)
        st = st[(st.seed == SEED) & (st.pool == "all_pairs") & (st.setting == a.stored_setting)]
        st = st.assign(params=st.params.fillna(""))
        for s in ("maxy", "meantop_100", "expdecay_0.1_top100", "expdecay_0.02_all"):
            unordered = sc[s].reshape(npairs, ns).max(axis=1).astype(np.float64)
            ours = E.evaluate_arrays(unordered, y_true)["auprc"]
            r = st[(st.scorer == STORED_KEYS[s][0]) & (st.params == STORED_KEYS[s][1])]
            check[s] = (float(ours), float(r.auprc.iloc[0]) if len(r) else None)

    # prefix trees
    levels = list(range(MAX_K, MIN_K - 1, -1))
    Etree = {d: 0 for d in levels}
    per_level_groups = {d: 0 for d in levels}
    big_groups = {d: 0 for d in levels}
    for k in range(M):
        v = S[:, k]
        for d in levels:
            _, cnt = np.unique(v >> np.uint64(2 * (MAX_K - d)), return_counts=True)
            cnt = cnt[cnt >= 2]
            Etree[d] += int((cnt * (cnt - 1) // 2).sum())
            per_level_groups[d] += len(cnt)
            big_groups[d] += int((cnt >= 10).sum())
    U = {}
    acc = 0
    for d in levels:
        acc += Etree[d]
        U[d] = acc
    Dc = np.cumsum(agg[::-1, 1])[::-1]  # D(d) = keys with max >= d
    Kc = np.cumsum(agg[::-1, 2])[::-1]
    Ec = np.cumsum(agg[::-1, 3])[::-1]
    Emc = np.cumsum(Em[:, ::-1], axis=1)[:, ::-1]  # per mask, emissions with y >= d
    level_rows = [dict(level=d, D=int(Dc[d]), K=int(Kc[d]), E=int(Ec[d]), Etree=Etree[d], U=U[d],
                       groups=per_level_groups[d], groups_ge10=big_groups[d]) for d in levels]

    # threshold-algorithm stop per score, for T = 5n (the pipeline budget) and T = n (a smaller budget, for comparison)
    order_cache = {}
    res = {}
    for tlabel, TT in (("T5n", T), ("Tn", n)):
        res[tlabel] = {}
        for s in SCORES:
            x = sc[s]
            sT_all = float(np.partition(x, len(x) - TT)[len(x) - TT])
            stop = None
            rows_s = []
            for d in levels:
                sel = maxy >= d
                nd = int(sel.sum())
                sTd = float(np.partition(x[sel], nd - TT)[nd - TT]) if nd >= TT else None
                tau = f_const(s, d - 1)
                ok = sTd is not None and sTd >= tau
                rows_s.append(dict(level=d, D=nd, sT_in_D=sTd, tau=tau, stop=ok))
                if ok and stop is None:
                    stop = d
            top_mask = x > sT_all
            res[tlabel][s] = dict(T=TT, sT_all=sT_all, stop_level=stop, certificate=stop is not None,
                                  cert_value_at_min_k=rows_s[-1]["sT_in_D"], cert_bound=f_const(s, MIN_K - 1),
                                  strictly_above_sT_all_in_D14=bool((maxy[top_mask] >= MIN_K).all()),
                                  n_strictly_above=int(top_mask.sum()), true_keys_strictly_above=int(key_true[top_mask].sum()),
                                  D_stop=int(Dc[stop]) if stop else int(Dc[MIN_K]),
                                  ratio=(int(Dc[stop]) if stop else int(Dc[MIN_K])) / TT, levels=rows_s)
            if tlabel == "T5n":
                order_cache[s] = stop

    # per-mask cost at the stop level of meantop_100 (or min_k)
    def mask_stats(d):
        e = Emc[:, d].astype(np.float64)
        srt = np.sort(e)[::-1]
        tot = e.sum()
        return dict(level=d, total=float(tot), median=float(np.median(e)), p90=float(np.percentile(e, 90)),
                    p99=float(np.percentile(e, 99)), max=float(e.max()), max_over_median=float(e.max() / max(np.median(e), 1)),
                    top5_share=float(srt[:5].sum() / tot) if tot else 0.0, top25_share=float(srt[:25].sum() / tot) if tot else 0.0,
                    gini=float(1 - 2 * np.sum(np.cumsum(np.sort(e)) / tot) / len(e) + 1 / len(e)) if tot else 0.0)
    comp_level = order_cache["meantop_100"] or MIN_K
    mstats = {s: mask_stats(order_cache[s] or MIN_K) for s in SCORES}

    # composition of groups at comp_level
    cls = dict(genuine=0, low_complexity=0, repeat_like=0, small=0)
    cls_groups = dict(genuine=0, low_complexity=0, repeat_like=0)
    d = comp_level
    for k in range(M):
        v = S[:, k] >> np.uint64(2 * (MAX_K - d))
        uq, inv, cnt = np.unique(v, return_inverse=True, return_counts=True)
        for gi in np.flatnonzero(cnt >= 2):
            g = int(cnt[gi])
            if g < 10:
                cls["small"] += g * (g - 1) // 2
                continue
            members = np.flatnonzero(inv == gi)
            rd = members % n
            orient = members >= n
            x1, x2 = np.triu_indices(len(members), 1)
            i, j = rd[x1], rd[x2]
            keep = i != j
            i, j, s_ = i[keep], j[keep], (orient[x1] != orient[x2])[keep].astype(np.int64)
            lo, hi = np.minimum(i, j), np.maximum(i, j)
            pidx = lo * n - lo * (lo + 1) // 2 + (hi - lo - 1)
            tot = int(len(lo))
            kidx = pidx * ns + (s_ if ns == 2 else 0)
            tru = int(key_true[kidx].sum())
            ovl = int(key_ovl[kidx].sum())
            ranks = [(int(uq[gi]) >> (2 * (d - 1 - t))) & 3 for t in range(d)]
            seq = "".join(BASES[(r + int(masks[k][t])) % 4] for t, r in enumerate(ranks))
            c = "genuine" if tot and ovl / tot >= 0.5 else ("low_complexity" if low_complexity(seq) else "repeat_like")
            cls[c] += tot
            cls_groups[c] += 1

    mean_len = float(lens.mean())
    model_level = math.log(n * M * mean_len / 2, 4)
    null_max = maxy[~key_true]
    Dnull = {d: int((null_max >= d).sum()) for d in levels}
    null_ovl = key_ovl[~key_true]
    Dnull_ovl = {d: int(((null_max >= d) & null_ovl).sum()) for d in levels}
    obs_level_n = max([d for d in levels if Dnull[d] >= n], default=None)
    for r in level_rows:
        r["D_null"] = Dnull[r["level"]]
        r["D_null_overlapping"] = Dnull_ovl[r["level"]]
    out = dict(name=a.name, kind=a.kind, n=n, rc=a.rc, T=T, mean_len=mean_len, n_true_keys=int(key_true.sum()),
               model_level_Dn=model_level, observed_deepest_level_with_Dnull_ge_n=obs_level_n,
               repro_check_auprc_ours_vs_stored=check, scores=res, mask_cost=mstats,
               composition=dict(level=comp_level, pairs=cls, groups=cls_groups), levels=level_rows)
    json.dump(out, open(os.path.join(a.out, a.name + ".json"), "w"), indent=1)
    print(a.name, "T", T, {s: (res["T5n"][s]["stop_level"], round(res["T5n"][s]["ratio"], 1)) for s in SCORES},
          "check", {k: round(v[0] - (v[1] or 0), 6) for k, v in check.items()})


if __name__ == "__main__":
    main()
