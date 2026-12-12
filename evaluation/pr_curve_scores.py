#!/usr/bin/env python3
"""Per-pair scores of every method on one NCTC data set, for precision-recall curves (all C(n, 2) pairs, unscored = 0).

Saves one .npz with the truth labels (theta >= 0.2) and one float32 score array per method, in np.triu_indices(n, 1) order:
  ours_expdecay_0.1_top100, ours_expdecay_0.02_all, ours_maxy   our C++ program, 500 masks, mask seed 1, no reverse complements
  authors_lexichash_500                                          the authors' Python LexicHash (upstream 39eb919), 500 hashes, --no_rc
  mash_k12_s500, mash_k12_s1000                                  Mash 2.3, -n (strand kept)
  minimap2_ava_pb                                                minimap2 2.31 ava-pb, overlap fraction, same-strand hits only
Same settings as the baseline table (evaluation/results/baselines), so the curves' AUPRC match its per-set values for seed 1.

  python3 evaluation/pr_curve_scores.py --fasta reads.fasta --gt gt.txt --cpp-bin lexichash --upstream LexicHash_upstream \
      --mash mash --minimap2 minimap2 --out scores_NCTC1080.npz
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


def to_array(sc, n):
    s = np.zeros(n * (n - 1) // 2, dtype=np.float32)
    for (i, j), v in sc.items():
        s[E.pair_index(i, j, n)] = v
    return s


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for k in ("fasta", "gt", "cpp_bin", "upstream", "mash", "minimap2", "out"):
        ap.add_argument("--" + k.replace("_", "-"), required=True)
    a = ap.parse_args()
    names = read_names(a.fasta)
    index = {nm: i for i, nm in enumerate(names)}
    n = len(names)
    y = E.true_pair_labels(E.load_true_pairs(a.gt, E.read_lengths(a.fasta)), n)
    out = {"labels": y}
    with tempfile.TemporaryDirectory() as wd:
        d = A.run_cpp(a.cpp_bin, a.fasta, wd, 500, 1, 5, os.path.join(wd, "masks.txt"), "lh", rc=False)
        S = A.read_sketches(os.path.join(d, "sketches.txt"))
        sc, _, _ = A.score_all_pairs(S, n, "no_rc", S.shape[1])
        out["ours_expdecay_0.1_top100"] = sc[("expdecay", "decay=0.1,top_k=100")]
        out["ours_expdecay_0.02_all"] = sc[("expdecay", "decay=0.02,top_k=all")]
        out["ours_maxy"] = sc[("maxy", "")]
        od = os.path.join(wd, "orig")
        env = dict(os.environ, PYTHONPATH=os.path.abspath(a.upstream))   # the authors' package, also where PYTHONSAFEPATH is set
        r = subprocess.run([sys.executable, os.path.join(a.upstream, "run_module.py"), "--out", od, "--fasta", a.fasta, "--method",
                            "lexichash", "--n_hash", "500", "--no_rc", "--n_cpu", "1"], capture_output=True, text=True, env=env)
        if r.returncode:
            raise SystemExit("authors' LexicHash failed:\n" + r.stderr[-1500:])
        out["authors_lexichash_500"] = to_array(read_aln(glob.glob(os.path.join(od, "aln_*.tsv"))[0], one_based=True), n)
        for s in (500, 1000):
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
            out["mash_k12_s%d" % s] = to_array(sc, n)
        paf = os.path.join(wd, "mm.paf")
        with open(paf, "w") as fh:
            subprocess.run([a.minimap2, "-x", "ava-pb", "-t", "1", a.fasta, a.fasta], check=True, stdout=fh, stderr=subprocess.DEVNULL)
        best = paf_scores(paf, index, fwd_only=True)
        out["minimap2_ava_pb"] = to_array({k: v[2] for k, v in best.items()}, n)
    np.savez_compressed(a.out, **out)
    for k, v in out.items():
        if k != "labels":
            print("%s AUPRC %.3f" % (k, E.evaluate_arrays(v.astype(np.float64), y)["auprc"]))


if __name__ == "__main__":
    main()
