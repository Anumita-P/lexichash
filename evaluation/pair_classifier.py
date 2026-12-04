#!/usr/bin/env python3
"""A learned pair scorer on top of the LexicHash match lengths, tested leave-one-data-set-out.

Why: the exp-decay and mean-of-top-k scores are fixed functions of the 500 match lengths of a read pair. A classifier
can learn the function, and also use the read lengths (the overlap fraction theta depends on them). The question is whether
that beats the best fixed score (mean of the top 100 match lengths) on data sets it has not seen.

  features   run the C++ program on each data set (500 masks, alpha 5, no reverse complements, one mask seed), take the
             candidate pairs of the pipeline, and write one row per candidate pair: features from the match lengths y (largest
             values at fixed ranks, means of the top k, exp-decay scores, counts of masks with y >= t) and the read lengths,
             plus the ground-truth label.
  loo        for each data set, train on the candidate pairs of the other data sets, score the held-out data set, and evaluate
             over ALL read pairs of that data set (pairs outside the candidate pool score 0, as in scorer_ablation.py),
             next to the fixed scores on the same candidates. Secondary metrics (lh_eval.secondary_metrics) are added.
  summary    mean over data sets, paired differences with a bootstrap interval over data sets.

  python3 evaluation/pair_classifier.py features --cpp-bin lexichash --fasta-dir sjs/filtered_fasta --gt-dir <dir with NAME.txt> --out feats
  python3 evaluation/pair_classifier.py loo --feats feats --fasta-dir ... --gt-dir ... --out results/pair_classifier
"""
import argparse
import glob
import os
import sys
import tempfile
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lh_eval as E  # noqa: E402
import scorer_ablation as SA  # noqa: E402
from multi_dataset_eval import boot_ci  # noqa: E402

RANKS = [1, 2, 3, 5, 10, 20, 50, 100, 200, 300, 500]  # i-th largest match length (1-based)
MEANS = [10, 50, 100]
COUNTS = [14, 16, 18, 20, 22, 24, 26, 28, 30, 32]
Y_FEATURES = (["y_top%d" % r for r in RANKS] + ["y_mean%d" % k for k in MEANS] + ["y_mean_all", "exp0.1", "exp0.01"]
              + ["n_ge%d" % t for t in COUNTS])
FEATURES = Y_FEATURES + ["len_min", "len_max"]


def pair_features(y, la, lb):
    """Feature matrix for y (m, H) uint8 match lengths and the lengths of the two reads."""
    H = y.shape[1]
    ys = np.sort(y, axis=1)[:, ::-1].astype(np.float64)
    cols = [ys[:, min(r, H) - 1] for r in RANKS]
    cum = np.cumsum(ys, axis=1)
    cols += [cum[:, min(k, H) - 1] / min(k, H) for k in MEANS] + [cum[:, -1] / H]
    for d in (0.1, 0.01):
        kk = min(100, H)
        cols.append(ys[:, :kk] @ (1.0 - d) ** np.arange(kk))
    cols += [(y >= t).sum(axis=1).astype(np.float64) for t in COUNTS]
    cols += [np.minimum(la, lb).astype(np.float64), np.maximum(la, lb).astype(np.float64)]
    return np.column_stack(cols)


def dataset_names(fasta_dir):
    return sorted(os.path.basename(f)[:-len("_reads.fasta")] for f in glob.glob(os.path.join(fasta_dir, "*_reads.fasta")))


def cmd_features(a):
    os.makedirs(a.out, exist_ok=True)
    for name in dataset_names(a.fasta_dir):
        dest = os.path.join(a.out, name + ".csv.gz")
        if os.path.exists(dest):
            continue
        t0 = time.time()
        fasta = os.path.join(a.fasta_dir, name + "_reads.fasta")
        lens = E.read_lengths(fasta)
        n = len(lens)
        true_pairs = E.load_true_pairs(os.path.join(a.gt_dir, name + ".txt"), lens)
        with tempfile.TemporaryDirectory() as wd:
            mask_file = os.path.join(wd, "masks.txt")
            out = SA.run_cpp(os.path.abspath(a.cpp_bin), fasta, wd, a.n_hash, a.seed, a.alpha, mask_file, "r", rc=False)
            S = SA.read_sketches(os.path.join(out, "sketches.txt"))
            cands = SA.read_pairs(os.path.join(out, "pairwise_results.txt"))
        ia = np.array([c[0] for c in cands]); ib = np.array([c[1] for c in cands])
        y = SA.prefix_len(S[ia] ^ S[ib])
        df = pd.DataFrame(pair_features(y, lens[ia], lens[ib]), columns=FEATURES)
        df.insert(0, "b", ib); df.insert(0, "a", ia)
        df["label"] = [1 if (int(i), int(j)) in true_pairs else 0 for i, j in zip(ia, ib)]
        df.insert(0, "dataset", name)
        df.to_csv(dest, index=False, float_format="%.6g")
        print("%s: %d reads, %d candidates, %d true pairs in pool of %d  (%.0f s)" %
              (name, n, len(df), int(df.label.sum()), len(true_pairs), time.time() - t0), flush=True)


def models():
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.neural_network import MLPClassifier
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    return {
        "logreg(y)": (lambda: make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=2000)), Y_FEATURES),
        "logreg(y+len)": (lambda: make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=2000)), FEATURES),
        "gbm(y)": (lambda: HistGradientBoostingClassifier(max_depth=4, learning_rate=0.1, max_iter=200, random_state=0), Y_FEATURES),
        "gbm(y+len)": (lambda: HistGradientBoostingClassifier(max_depth=4, learning_rate=0.1, max_iter=200, random_state=0), FEATURES),
        # the neural-network arm: the 500 masks have no order, so the input is the order-free summary of the match lengths
        # (sorted values, means, counts above thresholds), not an image of the sketch
        "mlp(y+len)": (lambda: make_pipeline(StandardScaler(), MLPClassifier(hidden_layer_sizes=(64, 32), alpha=1e-3, early_stopping=True,
                                                                              max_iter=300, random_state=0)), FEATURES),
    }


def cmd_loo(a):
    files = sorted(glob.glob(os.path.join(a.feats, "*.csv.gz")))
    D = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    names = sorted(D.dataset.unique())
    M = models()
    fixed = {"maxy": "y_top1", "expdecay(0.1,100)": "exp0.1", "meantop100": "y_mean100"}
    rows = []
    for name in names:
        t0 = time.time()
        fasta = os.path.join(a.fasta_dir, name + "_reads.fasta")
        lens = E.read_lengths(fasta); n = len(lens)
        gt = os.path.join(a.gt_dir, name + ".txt")
        y_true = E.true_pair_labels(E.load_true_pairs(gt, lens), n)
        th = E.theta_array(E.load_theta(gt, lens), n)
        test = D[D.dataset == name]; train = D[D.dataset != name]
        idx = E.pair_index(test.a.values, test.b.values, n)
        scores = {k: test[c].values.astype(np.float64) for k, c in fixed.items()}
        for mname, (mk, cols) in M.items():
            clf = mk().fit(train[cols].values, train.label.values)
            scores[mname] = clf.predict_proba(test[cols].values)[:, 1]
        for sname, sc in scores.items():
            full = np.zeros(n * (n - 1) // 2)
            if sname in M:
                full[idx] = sc + 1e-12          # probabilities may be tiny; keep every candidate above the pool's 0
            else:
                full[idx] = sc
            met = E.evaluate_arrays(full, y_true)
            met.update(E.secondary_metrics(full, th, y_true))
            rows.append(dict(dataset=name, scorer=sname, **met))
        print("%s done (%.0f s)" % (name, time.time() - t0), flush=True)
        pd.DataFrame(rows).to_csv(a.out + "_long.csv", index=False)
    pd.DataFrame(rows).to_csv(a.out + "_long.csv", index=False)
    summary(pd.DataFrame(rows), a.out + ".md")


def cmd_curve(a):
    """Learning curve: AUPRC on 12 fixed held-out data sets when the model is trained on m of the other 29 (3 random draws each)."""
    files = sorted(glob.glob(os.path.join(a.feats, "*.csv.gz")))
    D = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    names = sorted(D.dataset.unique())
    rng = np.random.RandomState(0)
    test_names = sorted(rng.choice(names, 12, replace=False).tolist())
    pool = [x for x in names if x not in test_names]
    M = models()
    use = {k: M[k] for k in ("logreg(y+len)", "gbm(y+len)")}
    info = {}
    for name in test_names:
        lens = E.read_lengths(os.path.join(a.fasta_dir, name + "_reads.fasta")); n = len(lens)
        yt = E.true_pair_labels(E.load_true_pairs(os.path.join(a.gt_dir, name + ".txt"), lens), n)
        t = D[D.dataset == name]
        info[name] = (n, yt, t, E.pair_index(t.a.values, t.b.values, n))

    def auprc(score_fn):
        out = []
        for name in test_names:
            n, yt, t, idx = info[name]
            full = np.zeros(n * (n - 1) // 2); full[idx] = score_fn(t) + 1e-12
            out.append(E.evaluate_arrays(full, yt)["auprc"])
        return float(np.mean(out))

    rows = [dict(model="meantop100 (no training)", m=0, draw=0, auprc=auprc(lambda t: t["y_mean100"].values)),
            dict(model="maxy (no training)", m=0, draw=0, auprc=auprc(lambda t: t["y_top1"].values))]
    for m in a.sizes:
        for draw in range(a.draws):
            chosen = rng.choice(pool, m, replace=False)
            tr = D[D.dataset.isin(chosen)]
            for mname, (mk, cols) in use.items():
                clf = mk().fit(tr[cols].values, tr.label.values)
                rows.append(dict(model=mname, m=m, draw=draw, auprc=auprc(lambda t: clf.predict_proba(t[cols].values)[:, 1])))
            print("m=%d draw %d done" % (m, draw), flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(a.out + "_curve.csv", index=False)
    g = df.groupby(["model", "m"]).auprc.agg(["mean", "std", "count"]).reset_index()
    L = ["# Learning curve of the learned pair scorer", "",
         "Test: 12 fixed held-out data sets (%s). Training: m data sets drawn at random from the other 29 (3 draws, mean and std over draws). "
         "No reverse complements, 500 masks, alpha 5 pool, AUPRC over all pairs." % ", ".join(test_names), "",
         "| model | m training data sets | mean AUPRC | std over draws |", "|---|---|---|---|"]
    for _, r in g.iterrows():
        L.append("| %s | %d | %.4f | %s |" % (r["model"], r["m"], r["mean"], "" if np.isnan(r["std"]) else "%.4f" % r["std"]))
    open(a.out + "_curve.md", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def cmd_calibration(a):
    """Are the predicted probabilities usable as a threshold across data sets? Leave-one-data-set-out logistic regression.

    Pools: the alpha 5 candidates the model was trained on, and smaller pools made from them (the 2n / 1n candidates with the longest
    maximum match, ties random), which have a different share of true pairs. Per data set: mean predicted probability against the observed
    share of true pairs, Brier score, expected calibration error (10 bins), and precision / recall of 'keep pairs with p >= 0.5' (recall
    counts all true pairs of the data set, not only those in the pool)."""
    from sklearn.metrics import brier_score_loss
    files = sorted(glob.glob(os.path.join(a.feats, "*.csv.gz")))
    D = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    names = sorted(D.dataset.unique())
    mk, cols = models()["logreg(y+len)"]
    rng = np.random.RandomState(0)
    rows, rel = [], []
    for name in names:
        lens = E.read_lengths(os.path.join(a.fasta_dir, name + "_reads.fasta")); n = len(lens)
        n_true = len(E.load_true_pairs(os.path.join(a.gt_dir, name + ".txt"), lens))
        test = D[D.dataset == name].reset_index(drop=True); train = D[D.dataset != name]
        clf = mk().fit(train[cols].values, train.label.values)
        p = clf.predict_proba(test[cols].values)[:, 1]
        order = np.lexsort((rng.random_sample(len(test)), -test["y_top1"].values))
        for pool, size in (("alpha 5", len(test)), ("alpha 2", 2 * n), ("alpha 1", n)):
            sel = order[:min(size, len(test))]
            pp, yy = p[sel], test.label.values[sel]
            bins = np.minimum((pp * 10).astype(int), 9)
            ece = sum(abs(pp[bins == b].mean() - yy[bins == b].mean()) * (bins == b).sum() for b in range(10) if (bins == b).any()) / len(pp)
            keep = pp >= 0.5
            rows.append(dict(dataset=name, pool=pool, n_pool=len(sel), base_rate=yy.mean(), mean_p=pp.mean(), brier=brier_score_loss(yy, pp), ece=ece,
                             n_kept=int(keep.sum()), precision=(yy[keep].mean() if keep.any() else np.nan), recall=yy[keep].sum() / n_true,
                             recall_pool=yy.sum() / n_true))
            if pool == "alpha 5":
                rel.append(pd.DataFrame(dict(bin=bins, p=pp, y=yy)))
        print(name, flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(a.out + "_calibration.csv", index=False)
    R = pd.concat(rel).groupby("bin").agg(n=("y", "size"), mean_p=("p", "mean"), observed=("y", "mean")).reset_index()
    L = ["# Calibration of the learned pair scorer across data sets", "",
         "Logistic regression on match lengths and read lengths, trained on the other 40 data sets (alpha 5 pools), %d data sets. "
         "Smaller pools are the 2n and 1n candidates with the longest maximum match." % len(names), "",
         "| pool | share of true pairs in the pool (mean, min-max) | mean predicted p (mean, min-max) | mean abs. gap | ECE (mean) | Brier (mean) | pairs kept at p >= 0.5 (mean, min-max) | precision at p >= 0.5 (mean, min-max) | recall at p >= 0.5 (mean, min-max) | recall of the whole pool (mean, min-max) |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    f = lambda x: "%.3f (%.3f-%.3f)" % (x.mean(), x.min(), x.max())
    for pool in ("alpha 5", "alpha 2", "alpha 1"):
        g = df[df.pool == pool]
        L.append("| %s | %s | %s | %.3f | %.3f | %.3f | %.0f (%d-%d) | %s | %s | %s |" % (
            pool, f(g.base_rate), f(g.mean_p), (g.mean_p - g.base_rate).abs().mean(), g.ece.mean(), g.brier.mean(),
            g.n_kept.mean(), g.n_kept.min(), g.n_kept.max(), f(g.precision.dropna()), f(g.recall), f(g.recall_pool)))
    L += ["", "Reliability, alpha 5 pools of all held-out data sets pooled:", "", "| predicted p (bin) | pairs | mean predicted | observed share true |", "|---|---|---|---|"]
    for _, r in R.iterrows():
        L.append("| %.1f-%.1f | %d | %.3f | %.3f |" % (r.bin / 10, (r.bin + 1) / 10, r.n, r.mean_p, r.observed))
    open(a.out + "_calibration.md", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def summary(df, path):
    order = ["maxy", "expdecay(0.1,100)", "meantop100", "logreg(y)", "logreg(y+len)", "gbm(y)", "gbm(y+len)", "mlp(y+len)"]
    order = [o for o in order if o in set(df.scorer)]
    L = ["# Learned pair scorer, leave-one-data-set-out", "",
         "%d NCTC data sets, no reverse complements, theta >= 0.2, 500 masks (one mask seed), pool = the alpha 5 candidates of the "
         "pipeline, evaluated over all read pairs (pairs outside the pool score 0). Each classifier is trained on the candidate "
         "pairs of the other data sets only. Secondary metrics: Spearman / Pearson of score against ground-truth theta on the true "
         "pairs that were scored, and the tie-aware overlap of the 1,000 best predicted pairs with the 1,000 best ground-truth pairs." % df.dataset.nunique(), "",
         "| scorer | AUPRC | AUROC | precision at n_true | Spearman | Pearson | top-1000 overlap |", "|---|---|---|---|---|---|---|"]
    for s in order:
        g = df[df.scorer == s]
        L.append("| %s | %.3f | %.3f | %.3f | %.3f | %.3f | %.3f |" % (s, g.auprc.mean(), g.auroc.mean(), g.precision_at_n_true.mean(),
                                                                       g.spearman.mean(), g.pearson.mean(), g.topk_overlap.mean()))
    P = df.pivot_table(index="dataset", columns="scorer", values="auprc")
    L += ["", "## Paired AUPRC difference over data sets (bootstrap 95 % interval)", "", "| scorer | against | mean difference | 95 % interval | better on |", "|---|---|---|---|---|"]
    for s in [o for o in order if o not in ("maxy", "expdecay(0.1,100)", "meantop100")]:
        for ref in ("meantop100", "maxy"):
            d = (P[s] - P[ref]).values
            lo, hi = boot_ci(d)
            L.append("| %s | %s | %+.3f | %+.3f to %+.3f | %d of %d |" % (s, ref, d.mean(), lo, hi, int((d > 0).sum()), len(d)))
    open(path, "w").write("\n".join(L) + "\n")
    print("\n".join(L))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    f = sub.add_parser("features")
    f.add_argument("--cpp-bin", required=True); f.add_argument("--fasta-dir", required=True); f.add_argument("--gt-dir", required=True)
    f.add_argument("--out", required=True); f.add_argument("--n-hash", type=int, default=500)
    f.add_argument("--seed", type=int, default=1); f.add_argument("--alpha", type=float, default=5)
    l = sub.add_parser("loo")
    l.add_argument("--feats", required=True); l.add_argument("--fasta-dir", required=True); l.add_argument("--gt-dir", required=True)
    l.add_argument("--out", required=True)
    c = sub.add_parser("curve")
    c.add_argument("--feats", required=True); c.add_argument("--fasta-dir", required=True); c.add_argument("--gt-dir", required=True)
    c.add_argument("--out", required=True); c.add_argument("--sizes", type=int, nargs="+", default=[2, 5, 10, 20, 29])
    c.add_argument("--draws", type=int, default=3)
    k = sub.add_parser("calibration")
    k.add_argument("--feats", required=True); k.add_argument("--fasta-dir", required=True); k.add_argument("--gt-dir", required=True)
    k.add_argument("--out", required=True)
    a = ap.parse_args()
    {"features": cmd_features, "loo": cmd_loo, "curve": cmd_curve, "calibration": cmd_calibration}[a.cmd](a)


if __name__ == "__main__":
    main()
