#!/usr/bin/env python3
"""Figure and table for the reverse-complement analysis.

Panels (A, B): mean AUPRC (+- standard deviation over mask seeds) of three scorers - the original max-y, exp-decay (decay 0.1, top
100) and the mean of the top 100 match lengths - in the three reverse-complement settings (no_rc, rc_fwd_rows_only, rc_strand_aware),
for one pipeline pool (default alpha 5). A is a mixed-strand data set (P. falciparum), B a single-strand one (NCTC1080).
Panel C: share of true pairs on opposite strands, per data set, from evaluation/strand_composition.py (P. falciparum highlighted).

Inputs are the raw result files of evaluation/scorer_ablation.py and the csv of strand_composition.py. From the repository root:

  python3 evaluation/plot_rc_analysis.py \
      --mixed evaluation/results/aqua_extra/scorer_ablation_Pfalciparum_8seeds.csv --mixed-name "P. falciparum (mixed strands)" \
      --single evaluation/results/aqua_extra/scorer_ablation_NCTC1080_rc5.csv --single-name "NCTC1080 (one strand)" \
      --strand-csv evaluation/results/strand_composition.csv --out evaluation/results/rc_analysis

Writes <out>.png, <out>.svg and <out>_table.md (the same numbers as a table, with the paired change and the number of seeds in which
the exp-decay score is better than max-y).
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

SETTINGS = [("no_rc", "no reverse\ncomplements"), ("rc_fwd_rows_only", "reverse compl.,\nforward rows only"),
            ("rc_strand_aware", "reverse compl.,\nstrand-aware rows")]
SCORERS = [("maxy", None, "max-y (original)"), ("expdecay", "decay=0.1,top_k=100", "exp-decay (0.1, top 100)"),
           ("meantop", "top_k=100", "mean of top 100")]
# categorical slots 1-3 of the reference palette (validated, light surface); the validator warns that orange and aqua are
# below 3:1 on white, so every bar carries its value and the table is written next to the figure.
COLORS = ["#257de0", "#f47230", "#00b894"]
INK, INK2, GRID, GRAY, ACCENT = "#191919", "#666666", "#e6e6e6", "#b8b8b8", "#257de0"


def per_seed(raw, pool, setting, scorer, params):
    d = raw[(raw.pool == pool) & (raw.setting == setting) & (raw.scorer == scorer)]
    if params is None:
        d = d[d.params.isna()]
    else:
        d = d[d.params == params]
    return d.set_index("seed").auprc.sort_index()


def collect(raw, pool):
    out = {}
    for s, _ in SETTINGS:
        for sc, par, _ in SCORERS:
            out[(s, sc)] = per_seed(raw, pool, s, sc, par)
    return out


def style(ax):
    ax.set_facecolor("white")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#999999")
    ax.tick_params(colors=INK2, labelsize=8.5)
    ax.yaxis.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def bars(ax, vals, title):
    w, gap = 0.26, 0.02
    x0 = np.arange(len(SETTINGS))
    for k, (sc, _, label) in enumerate(SCORERS):
        m = [vals[(s, sc)].mean() for s, _ in SETTINGS]
        sd = [vals[(s, sc)].std(ddof=1) if len(vals[(s, sc)]) > 1 else 0.0 for s, _ in SETTINGS]
        xs = x0 + (k - 1) * (w + gap)
        ax.bar(xs, m, width=w, color=COLORS[k], label=label, zorder=3)
        ax.errorbar(xs, m, yerr=sd, fmt="none", ecolor=INK, elinewidth=0.9, capsize=2.2, zorder=4)
        for x, v, e in zip(xs, m, sd):
            ax.text(x, v + e + 0.012, "%.2f" % v, ha="center", va="bottom", fontsize=7.5, color=INK)
    ax.set_xticks(x0)
    ax.set_xticklabels([lab for _, lab in SETTINGS], fontsize=8.5, color=INK2)
    ax.set_ylabel("AUPRC (mean over seeds)", fontsize=9, color=INK2)
    ax.set_title(title, loc="left", fontsize=10.5, color=INK, fontweight="bold")
    top = max(v.mean() + (v.std(ddof=1) if len(v) > 1 else 0.0) for v in vals.values())
    ax.set_ylim(0, max(top * 1.15, 0.1))
    style(ax)


def table(vals_by_name, pool):
    lines = ["# Reverse-complement analysis: AUPRC by setting and scorer (pool %s)\n" % pool,
             "Mean +- standard deviation over mask seeds. 'better' = seeds in which the scorer beats max-y (paired by seed).\n"]
    for name, vals in vals_by_name:
        lines += ["## %s\n" % name, "| setting | max-y | exp-decay (0.1, top 100) | change (better) | mean of top 100 | change (better) |",
                  "|---|---|---|---|---|---|"]
        for s, _ in SETTINGS:
            a, b, c = vals[(s, "maxy")], vals[(s, "expdecay")], vals[(s, "meantop")]
            def f(x):
                return "%.3f +- %.3f" % (x.mean(), x.std(ddof=1) if len(x) > 1 else 0.0)
            lines.append("| %s | %s | %s | %+.3f (%d/%d) | %s | %+.3f (%d/%d) |" % (
                s, f(a), f(b), (b - a).mean(), int((b > a).sum()), len(a), f(c), (c - a).mean(), int((c > a).sum()), len(a)))
        lines.append("")
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mixed", required=True)
    ap.add_argument("--mixed-name", default="mixed-strand data set")
    ap.add_argument("--single", required=True)
    ap.add_argument("--single-name", default="single-strand data set")
    ap.add_argument("--strand-csv", required=True)
    ap.add_argument("--pool", default="pipeline_a5")
    ap.add_argument("--out", required=True, help="output prefix")
    a = ap.parse_args()

    vm = collect(pd.read_csv(a.mixed), a.pool)
    vs = collect(pd.read_csv(a.single), a.pool)
    st = pd.read_csv(a.strand_csv)
    st["frac_minus"] = pd.to_numeric(st.frac_minus)
    st = st.sort_values("frac_minus", ascending=False).reset_index(drop=True)

    fig = plt.figure(figsize=(11, 8.2), facecolor="white")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], hspace=0.5, wspace=0.22)
    axa, axb, axc = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])
    bars(axa, vm, "A  " + a.mixed_name)
    bars(axb, vs, "B  " + a.single_name)
    h, l = axa.get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=3, frameon=False, fontsize=9, labelcolor=INK, bbox_to_anchor=(0.5, 0.995))

    colors = [ACCENT if d.startswith("Pfalc") else GRAY for d in st.dataset]
    x = np.arange(len(st))
    axc.bar(x, st.frac_minus * 100, width=0.72, color=colors, zorder=3)
    axc.set_ylabel("true pairs on opposite strands (%)", fontsize=9, color=INK2)
    axc.set_title("C  Share of true overlaps on opposite strands, estimated from shared k-mers", loc="left", fontsize=10.5,
                  color=INK, fontweight="bold")
    axc.set_xticks(x)
    axc.set_xticklabels([d.replace("Pfalciparum", "P. falciparum") for d in st.dataset], rotation=90, fontsize=6.5, color=INK2)
    nct = st[~st.dataset.str.startswith("Pfalc")]
    axc.text(len(st) - 1, max(2.0, nct.frac_minus.max() * 100 + 1.5),
             "41 NCTC data sets: at most %.1f %%" % (nct.frac_minus.max() * 100), ha="right", va="bottom", fontsize=8.5, color=INK2)
    pf = st[st.dataset.str.startswith("Pfalc")]
    if len(pf):
        axc.text(0.6, pf.frac_minus.iloc[0] * 100, "%.0f %%" % (pf.frac_minus.iloc[0] * 100), ha="left", va="center", fontsize=8.5,
                 color=INK)
    style(axc)
    fig.savefig(a.out + ".png", dpi=200, facecolor="white", bbox_inches="tight")
    fig.savefig(a.out + ".svg", facecolor="white", bbox_inches="tight")
    with open(a.out + "_table.md", "w") as fh:
        fh.write(table([(a.mixed_name, vm), (a.single_name, vs)], a.pool))
    print("wrote %s.png, %s.svg, %s_table.md" % (a.out, a.out, a.out))


if __name__ == "__main__":
    main()
