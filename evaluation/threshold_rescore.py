#!/usr/bin/env python3
"""U1: do the method rankings of the baseline table depend on the truth threshold (overlap fraction >= 0.2)?

For one NCTC data set, scores every unordered read pair once with each method, then computes AUPRC (all pairs, unscored = 0)
with the truth threshold theta in {0.1, 0.2, 0.3}. Same settings as evaluation/pr_curve_scores.py and the baseline table:
  ours (C++, mask seed 1, no reverse complements): the five fixed scorers of baseline_summary.OURS, at 100 and 500 masks
  authors' LexicHash (upstream 39eb919, --no_rc, one run): 100 and 500 hashes
  Mash 2.3 (-n, k = 12): 100, 500 and 1,000 hashes
  minimap2 2.31 ava-pb: overlap fraction from coordinates, same-strand hits only
One mask seed and one run each (the baseline table averages 3 seeds for ours), so theta = 0.2 values differ slightly from it;
the comparison across theta is within this run. Writes <out-dir>/<set>.csv; a set with an existing CSV is skipped.

  python3 evaluation/threshold_rescore.py --fasta reads.fasta --gt gt.txt --name NCTC1080 --cpp-bin lexichash \
      --upstream LexicHash_upstream --mash mash --minimap2 minimap2 --out-dir results/threshold
"""
import argparse
import glob
import os
import subprocess
import sys
import tempfile

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lh_eval as E  # noqa: E402
import scorer_ablation as A  # noqa: E402
from baseline_minimap2 import read_names, paf_scores  # noqa: E402
from run_original import read_aln  # noqa: E402

THETAS = (0.1, 0.2, 0.3)
OURS = [(("maxy", ""), "maxy"), (("expdecay", "decay=0.1,top_k=100"), "expdecay_0.1_top100"), (("meantop", "top_k=100"), "mean_top100"),
        (("expdecay", "decay=0.02,top_k=all"), "expdecay_0.02_all"), (("count_ge", "t=14"), "count_ge14")]


def pair_theta(gt_path, lens, n):
    """Largest overlap fraction a / (len_i + len_j - a) per unordered pair (0 if none), np.triu_indices(n, 1) order.
    Same rules as lh_eval.load_true_pairs (longest alignment of a pair, self-alignments ignored)."""
    best = {}
    with open(gt_path) as fh:
        for line in fh:
            p = line.split()
            if len(p) < 3:
                continue
            i, j, a = int(p[0]), int(p[1]), float(p[2])
            if i == j:
                continue
            k = (i, j) if i < j else (j, i)
            if a > best.get(k, 0.0):
                best[k] = a
    th = np.zeros(n * (n - 1) // 2, dtype=np.float32)
    for (i, j), a in best.items():
        d = lens[i] + lens[j] - a
        if d > 0:
            th[E.pair_index(i, j, n)] = a / d
    return th


def to_array(sc, n):
    s = np.zeros(n * (n - 1) // 2, dtype=np.float32)
    for (i, j), v in sc.items():
        s[E.pair_index(i, j, n)] = v
    return s


def all_scores(a, n, index):
    out = {}
    with tempfile.TemporaryDirectory() as wd:
        for H in (100, 500):
            d = A.run_cpp(a.cpp_bin, a.fasta, wd, H, 1, 5, os.path.join(wd, "masks%d.txt" % H), "lh%d" % H, rc=False)
            S = A.read_sketches(os.path.join(d, "sketches.txt"))
            sc, _, _ = A.score_all_pairs(S, n, "no_rc", S.shape[1])
            for key, lab in OURS:
                out[("ours_" + lab, H)] = sc[key]
            od = os.path.join(wd, "orig%d" % H)
            env = dict(os.environ, PYTHONPATH=os.path.abspath(a.upstream))
            r = subprocess.run([sys.executable, os.path.join(a.upstream, "run_module.py"), "--out", od, "--fasta", a.fasta, "--method",
                                "lexichash", "--n_hash", str(H), "--no_rc", "--n_cpu", "1"], capture_output=True, text=True, env=env)
            if r.returncode:
                raise SystemExit("authors' LexicHash failed:\n" + r.stderr[-1500:])
            out[("authors_lexichash", H)] = to_array(read_aln(glob.glob(os.path.join(od, "aln_*.tsv"))[0], one_based=True), n)
        for s in (100, 500, 1000):
            base = os.path.join(wd, "m%d" % s)
            subprocess.run([a.mash, "sketch", "-n", "-i", "-k", "12", "-s", str(s), "-p", "1", "-o", base, a.fasta], check=True,
                           capture_output=True)
            txt = subprocess.run([a.mash, "dist", base + ".msh", base + ".msh"], check=True, capture_output=True, text=True).stdout
            sc = {}
            for line in txt.splitlines():
                p = line.split("\t")
                i, j = index[p[0]], index[p[1]]
                if i < j:
                    sh, tot = p[4].split("/")
                    if float(sh) > 0:
                        sc[(i, j)] = float(sh) / float(tot)
            out[("mash_k12", s)] = to_array(sc, n)
        paf = os.path.join(wd, "mm.paf")
        with open(paf, "w") as fh:
            subprocess.run([a.minimap2, "-x", "ava-pb", "-t", "1", a.fasta, a.fasta], check=True, stdout=fh, stderr=subprocess.DEVNULL)
        best = paf_scores(paf, index, fwd_only=True)
        out[("minimap2_ava_pb", 0)] = to_array({k: v[2] for k, v in best.items()}, n)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ("fasta", "gt", "name", "cpp_bin", "upstream", "mash", "minimap2", "out_dir"):
        ap.add_argument("--" + k.replace("_", "-"), required=True)
    a = ap.parse_args()
    dest = os.path.join(a.out_dir, a.name + ".csv")
    if os.path.exists(dest):
        print("exists:", dest)
        return
    os.makedirs(a.out_dir, exist_ok=True)
    names = read_names(a.fasta)
    n = len(names)
    th = pair_theta(a.gt, E.read_lengths(a.fasta), n)
    # check: theta = 0.2 labels equal the standard loader's
    y02 = E.true_pair_labels(E.load_true_pairs(a.gt, E.read_lengths(a.fasta)), n)
    assert np.array_equal(y02.astype(bool), th >= 0.2), "theta array disagrees with lh_eval at 0.2"
    sc = all_scores(a, n, {nm: i for i, nm in enumerate(names)})
    rows = ["set,method,sketch,theta,n_pos,auprc"]
    for t in THETAS:
        y = (th >= t).astype(np.uint8)
        for (m, s), v in sc.items():
            rows.append("%s,%s,%d,%.1f,%d,%.6f" % (a.name, m, s, t, int(y.sum()), E.evaluate_arrays(v.astype(np.float64), y)["auprc"]))
    with open(dest + ".tmp", "w") as fh:
        fh.write("\n".join(rows) + "\n")
    os.replace(dest + ".tmp", dest)
    print("done", a.name, len(rows) - 1, "rows")


if __name__ == "__main__":
    main()
