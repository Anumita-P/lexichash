#!/usr/bin/env python3
"""Batch 45 summary: per-data-set tables and a summary by read type from evaluation/retrieval_workload.py outputs.

  python3 evaluation/retrieval_workload_summary.py --dir evaluation/results/batch45/per_dataset --out evaluation/results/batch45

Writes per_dataset_long.csv (one row per data set, budget and score), per_dataset.md (one table per score, T = 5n) and
by_kind.md. Costs are operation counts from the trees and pair grades (proxies), not timings.
"""
import argparse
import glob
import json
import os

import numpy as np
import pandas as pd

SCORES = ["maxy", "expdecay_0.1_top100", "meantop_100", "expdecay_0.02_all", "count_ge_14", "lik"]
LABEL = {"maxy": "max y", "expdecay_0.1_top100": "exp-decay 0.1, top 100", "meantop_100": "mean of top 100",
         "expdecay_0.02_all": "exp-decay 0.02, all masks", "count_ge_14": "count of y >= 14", "lik": "likelihood-style"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rows = []
    for f in sorted(glob.glob(os.path.join(a.dir, "*.json"))):
        d = json.load(open(f))
        lv = {r["level"]: r for r in d["levels"]}
        for t in ("T5n", "Tn"):
            for s in SCORES:
                r = d["scores"][t][s]
                L = r["stop_level"] or 14
                x = lv[L]
                mc = d["mask_cost"][s]
                rows.append(dict(
                    dataset=d["name"], kind=d["kind"], n=d["n"], rc=d["rc"], true_keys=d["n_true_keys"], budget=t, T=r["T"],
                    score=s, sT=r["sT_all"], stop_level=r["stop_level"], certificate=r["certificate"],
                    cert_value=r["cert_value_at_min_k"], cert_bound=r["cert_bound"],
                    top_above_sT_all_grouped=r["strictly_above_sT_all_in_D14"],
                    true_share_above_sT=(r["true_keys_strictly_above"] / r["n_strictly_above"]) if r["n_strictly_above"] else np.nan,
                    level_used=L, D=x["D"], ratio=x["D"] / r["T"], D_null=x["D_null"], K=x["K"], E=x["E"], Etree=x["Etree"],
                    U_current=x["U"], dup_within_mask_nesting=1 - x["Etree"] / x["U"] if x["U"] else np.nan,
                    dup_self_rc=(x["Etree"] - x["E"]) / x["Etree"] if x["Etree"] else np.nan,
                    dup_rc_pairing=1 - x["K"] / x["E"] if x["E"] else np.nan,
                    dup_across_masks=1 - x["D"] / x["K"] if x["K"] else np.nan,
                    groups=x["groups"], groups_ge10=x["groups_ge10"],
                    mask_level=mc["level"], mask_median=mc["median"], mask_p99=mc["p99"], mask_max=mc["max"],
                    mask_max_over_median=mc["max_over_median"], mask_top5_share=mc["top5_share"], mask_top25_share=mc["top25_share"],
                    mask_gini=mc["gini"], model_level=d["model_level_Dn"], obs_level_Dnull_ge_n=d["observed_deepest_level_with_Dnull_ge_n"],
                    null_ovl_share_at_obs=(lv[d["observed_deepest_level_with_Dnull_ge_n"]]["D_null_overlapping"] /
                                           max(lv[d["observed_deepest_level_with_Dnull_ge_n"]]["D_null"], 1)) if d["observed_deepest_level_with_Dnull_ge_n"] else np.nan,
                    comp_level=d["composition"]["level"], **{"comp_" + k: v for k, v in d["composition"]["pairs"].items()},
                    repro=max(abs(v[0] - v[1]) for v in d["repro_check_auprc_ours_vs_stored"].values()) if d["repro_check_auprc_ours_vs_stored"] else np.nan))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(a.out, "per_dataset_long.csv"), index=False)

    # per-data-set tables, T = 5n
    L = ["# Retrieval workload per data set (batch 45; T = 5n keys, mask seed 1, 500 masks)", "",
         "Stop = the threshold-algorithm stopping level (the highest level d with at least T grouped keys whose T-th score is "
         ">= f(d-1, ..., d-1)); 'fail' = no level >= 14 qualifies (end-of-run certificate fails; then the volumes are those of "
         "exact retrieval among grouped pairs, at level 14). D = distinct keys with max-y >= level; U = what the current code "
         "visits (nested groups, unordered); E = row-pair emissions; duplicate shares: nesting = 1 - Etree/U, rc pairing = "
         "1 - K/E, across masks = 1 - D/K. Mask cost = row-pair emissions per mask down to the level (operation counts).", ""]
    for s in SCORES:
        x = df[(df.budget == "T5n") & (df.score == s)]
        L += ["## " + LABEL[s], "",
              "| data set | type | T | T-th score | stop | D | D/T | U (current) | nesting dup | rc dup | across-mask dup | mask max/median | top-5 mask share | certificate |",
              "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
        for _, r in x.iterrows():
            L.append("| %s | %s | %d | %.3g | %s | %d | %.2f | %d | %.2f | %s | %.2f | %.2f | %.3f | %s |" % (
                r.dataset, r.kind, r["T"], r.sT, int(r.stop_level) if pd.notna(r.stop_level) else "fail", r.D, r.ratio, r.U_current,
                r.dup_within_mask_nesting, "%.2f" % r.dup_rc_pairing if r.rc else "-", r.dup_across_masks,
                r.mask_max_over_median, r.mask_top5_share, "pass" if r.certificate else "fail"))
        L.append("")
    open(os.path.join(a.out, "per_dataset.md"), "w").write("\n".join(L) + "\n")

    # by kind
    K = ["# Retrieval workload by read type (batch 45)", "",
         "Medians over the data sets of each type (ranges in brackets); certificate = number of data sets where it passes.", ""]
    for t in ("T5n", "Tn"):
        K += ["## Budget %s" % ("T = 5n (the pipeline's)" if t == "T5n" else "T = n (for comparison)"), "",
              "| type | sets | score | certificate passes | stop level | D/T | U(current)/T | across-mask dup | top-5 mask share | mask max/median |",
              "|---|---|---|---|---|---|---|---|---|---|"]
        for kind, g0 in df[df.budget == t].groupby("kind"):
            for s in SCORES:
                g = g0[g0.score == s]
                st = g.stop_level.dropna()
                K.append("| %s | %d | %s | %d of %d | %s | %.2f [%.2f-%.2f] | %.1f [%.1f-%.1f] | %.2f | %.3f | %.2f |" % (
                    kind, len(g), LABEL[s], int(g.certificate.sum()), len(g),
                    ("%d [%d-%d]" % (st.median(), st.min(), st.max())) if len(st) else "-",
                    g.ratio.median(), g.ratio.min(), g.ratio.max(), (g.U_current / g["T"]).median(), (g.U_current / g["T"]).min(),
                    (g.U_current / g["T"]).max(), g.dup_across_masks.median(), g.mask_top5_share.median(), g.mask_max_over_median.median()))
        K.append("")
    c = df[(df.budget == "T5n") & (df.score == "meantop_100")]
    tot = c[["comp_genuine", "comp_low_complexity", "comp_repeat_like", "comp_small"]].sum(axis=1)
    K += ["## Where the pairs at the composition level come from (mean of top 100 stop level, or 14)", "",
          "| type | sets | level (median) | small groups (< 10) | large, mostly overlapping pairs | large, low complexity or AT/GC-biased | large, repeat-like |",
          "|---|---|---|---|---|---|---|"]
    c = c.assign(x_sm=c.comp_small / tot, x_ge=c.comp_genuine / tot, x_lc=c.comp_low_complexity / tot, x_rp=c.comp_repeat_like / tot)
    for kind, g in c.groupby("kind"):
        K.append("| %s | %d | %d | %.3f | %.3f | %.3f | %.3f |" % (kind, len(g), g.comp_level.median(), g.x_sm.median(), g.x_ge.median(),
                                                                  g.x_lc.median(), g.x_rp.median()))
    K += ["", "## Null-pair level: model prediction against observation", "",
          "Model (Section 6.1 of the log; a prediction, not a result): |D_null(d)| ~ n at d ~ log4(n m L / 2). Observed: the deepest "
          "level at which at least n null (false) keys reach that level in some mask.", "",
          "| type | sets | model level (median) | observed level (median) | observed range | share of those null keys with a recorded overlap (theta < 0.2) |", "|---|---|---|---|---|---|"]
    u = df[(df.budget == "T5n") & (df.score == "maxy")]
    for kind, g in u.groupby("kind"):
        K.append("| %s | %d | %.1f | %s | %s | %.2f |" % (kind, len(g), g.model_level.median(), g.obs_level_Dnull_ge_n.median(),
                                                  "%s-%s" % (g.obs_level_Dnull_ge_n.min(), g.obs_level_Dnull_ge_n.max()), g.null_ovl_share_at_obs.median()))
    K += ["", "Reproduction check: largest |AUPRC difference| between these regenerated seed-1 sketches and the stored seed-1 "
          "all-pairs results, over data sets with stored results: %.2g." % df.repro.max()]
    open(os.path.join(a.out, "by_kind.md"), "w").write("\n".join(K) + "\n")
    print("\n".join(K))


if __name__ == "__main__":
    main()
