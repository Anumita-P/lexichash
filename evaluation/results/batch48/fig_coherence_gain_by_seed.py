# Draws fig_coherence_gain_by_seed.png from coherence_gain_ci*.csv and summary_seed*.json in this folder.
# Methods:
# 1. Keys = read pairs with strand that share >= 14 bases in >= 2 masks, labelled truth (theta >= 0.2, self lines excluded)
#    or unsupported; 20 independent mask seeds, same 2,000 P. falciparum reads.
# 2. Per seed, two 5-fold cross-validated logistic models (one fixed split): base = log matching masks, longest shared prefix,
#    log lengths of both reads; the coherence model adds offset coherence.
# 3. Gain = AUPRC(coherence) - AUPRC(base), for keys with >= 2 matching masks and, refitted, for keys with 2-9.
# 4. Bars: 95% intervals, 500 bootstrap resamples of reads over the fixed out-of-fold predictions.
# 5. Panel c: share of the remaining gap closed = gain / (1 - base AUPRC), point estimates only.
import json
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left",
                     "savefig.dpi": 400, "savefig.bbox": "tight"})
ci = pd.concat([pd.read_csv(HERE / "coherence_gain_ci.csv"), pd.read_csv(HERE / "coherence_gain_ci_5to20.csv")])
ci = ci.sort_values("seed").reset_index(drop=True)
sm = {s: json.load(open(HERE / f"summary_seed{s}.json")) for s in ci.seed}
ci["share_all"] = [(sm[s]["auprc_all_coh"] - sm[s]["auprc_all_base"]) / (1 - sm[s]["auprc_all_base"]) for s in ci.seed]
ci["share_29"] = [(sm[s]["auprc_n2to9_coh"] - sm[s]["auprc_n2to9_base"]) / (1 - sm[s]["auprc_n2to9_base"]) for s in ci.seed]
C_ALL, C_29 = "#3B6EA5", "#C0662B"
x = ci.seed.values

fig = plt.figure(figsize=(7.2, 4.9))
gs = fig.add_gridspec(2, 2, hspace=0.62, wspace=0.34)
axa, axb, axc = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])
for ax, col, c, mk, title in ((axa, "gain_all", C_ALL, "o", "≥ 2 masks: above zero in all seeds"),
                              (axb, "gain_2to9", C_29, "s", "2–9 masks: larger, all above zero")):
    lo, hi, v = ci[col + "_lo"].values, ci[col + "_hi"].values, ci[col].values
    ax.errorbar(x, v, yerr=[v - lo, hi - v], fmt=mk, color=c, ms=4, lw=1, capsize=0)
    ax.axhline(0, color="#6B6B6B", lw=0.8)
    ax.set_ylim(0, hi.max() * 1.12); ax.set_xlim(0.3, 20.7); ax.set_xticks([1, 5, 10, 15, 20])
    ax.set_xlabel("Mask seed"); ax.set_ylabel("AUPRC gain"); ax.set_title(title)
axc.plot(x - 0.15, ci.share_all, "o", color=C_ALL, ms=4.5)
axc.plot(x + 0.15, ci.share_29, "s", color=C_29, ms=4.5)
for v, c in ((ci.share_all.median(), C_ALL), (ci.share_29.median(), C_29)):
    axc.axhline(v, color=c, lw=0.8, ls="--")
axc.set_ylim(0, 0.36); axc.set_xlim(0.3, 22.6); axc.set_xticks([1, 5, 10, 15, 20])
axc.set_xlabel("Mask seed"); axc.set_ylabel("Share of remaining\nAUPRC gap closed")
axc.set_title("Coherence closes about a fifth of the remaining gap in both groups")
axc.text(20.9, ci.share_29.median() + 0.012, f"2–9 masks\nmedian {ci.share_29.median():.2f}", color="#A0521F", fontsize=7, va="bottom")
axc.text(20.9, ci.share_all.median() - 0.012, f"≥ 2 masks\nmedian {ci.share_all.median():.2f}", color="#2F5A88", fontsize=7, va="top")
for ax, l, dx in ((axa, "a", -0.2), (axb, "b", -0.2), (axc, "c", -0.075)):
    ax.text(dx, 1.02, l, transform=ax.transAxes, fontweight="bold", fontsize=10, ha="left", va="bottom")
fig.savefig(HERE / "fig_coherence_gain_by_seed.png")
