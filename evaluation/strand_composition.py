#!/usr/bin/env python3
"""How many of the true overlaps of a data set are on opposite strands?

The ground truths of the Spectral Jaccard Similarity repository (41 NCTC data sets) have no strand column, and
evaluation/prepare_nctc.py writes '+' on every line, so "all lines are '+'" says nothing about the reads. This script
estimates the strand of every true pair (theta >= 0.2) from the reads themselves:

    f = number of k-mers that read i and read j share
    r = number of k-mers that read i and the reverse complement of read j share

The pair is called '+' if f >= --min-ratio * r, '-' if r >= --min-ratio * f, and undecided otherwise (also if max(f, r) <
--min-shared). With PacBio reads (10-15 % errors) a true overlap of a few kb shares hundreds of 20-mers on the right strand and
few on the wrong one. Low-complexity, AT-rich reads share many k-mers with their own reverse complement, so a plain f > r
comparison is wrong for about 11 % of the pairs of P. falciparum (checked against its real strand labels with --labelled);
with the ratio rule the calls that are made agree with the labels for 99.4 % of the pairs, and the rest are left undecided.

  python3 evaluation/strand_composition.py --sjs-repo ~/sjs \
      --labelled Pfalciparum LexicHash-main/data/p_falciparum/reads.fasta.gz LexicHash-main/data/p_falciparum/ground_truth.txt \
      --out-csv evaluation/results/strand_composition.csv

Output columns: data set, reads, true pairs, pairs checked, plus / minus / undecided counts, fraction of '-' among decided pairs,
and (for labelled data sets) agreement with the labels of the ground truth.
"""
import argparse
import csv
import os
import sys
from multiprocessing import Pool

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lh_eval as E  # noqa: E402
import multi_dataset_eval as M  # noqa: E402

CODE = np.full(256, 0, dtype=np.uint8)
for _c, _v in zip("ACGT", range(4)):
    CODE[ord(_c)] = _v
    CODE[ord(_c.lower())] = _v


def read_sequences(path):
    import pyfastx
    return [rec[1] for rec in pyfastx.Fastx(path)]


def kmer_codes(arr, k):
    """Sorted unique 2-bit codes of all k-mers of an array of values 0-3."""
    if len(arr) < k:
        return np.zeros(0, dtype=np.uint64)
    n = len(arr) - k + 1
    codes = np.zeros(n, dtype=np.uint64)
    for t in range(k):
        codes = (codes << np.uint64(2)) | arr[t:t + n].astype(np.uint64)
    return np.unique(codes)


class Sketches:
    """k-mer sets of a read and of its reverse complement, computed when first needed."""

    def __init__(self, seqs, k):
        self.seqs, self.k, self.fwd, self.rev = seqs, k, {}, {}

    def _arr(self, i):
        return CODE[np.frombuffer(self.seqs[i].encode("ascii"), dtype=np.uint8)]

    def f(self, i):
        if i not in self.fwd:
            self.fwd[i] = kmer_codes(self._arr(i), self.k)
        return self.fwd[i]

    def r(self, i):
        if i not in self.rev:
            self.rev[i] = kmer_codes(3 - self._arr(i)[::-1], self.k)
        return self.rev[i]


def label_lookup(gt_path, true_pairs):
    """strand label of the longest alignment of each true pair, from a ground truth with a strand column."""
    best = {}
    with open(gt_path) as fh:
        for line in fh:
            p = line.split()
            if len(p) < 4:
                continue
            i, j, a = int(p[0]), int(p[1]), float(p[2])
            key = (i, j) if i < j else (j, i)
            if key in true_pairs and a > best.get(key, (0.0, ""))[0]:
                best[key] = (a, p[3])
    return {k: v[1] for k, v in best.items()}


def analyse(job):
    name, fasta, gt, k, min_shared, min_ratio, max_pairs, labelled, seed = job
    seqs = read_sequences(fasta)
    lens = np.array([len(s) for s in seqs])
    if labelled:
        true_pairs = E.load_true_pairs(gt, lens)
        labels = label_lookup(gt, true_pairs)
    else:
        tmp = "/tmp/strand_gt_%s.txt" % name
        M.convert_gt(gt, tmp)
        true_pairs = E.load_true_pairs(tmp, lens)
        os.remove(tmp)
        labels = {}
    pairs = sorted(true_pairs)
    if max_pairs and len(pairs) > max_pairs:
        rng = np.random.RandomState(seed)
        pairs = [pairs[x] for x in sorted(rng.choice(len(pairs), max_pairs, replace=False))]
    sk = Sketches(seqs, k)
    plus = minus = und = agree = lab_n = 0
    for (i, j) in pairs:
        f = len(np.intersect1d(sk.f(i), sk.f(j), assume_unique=True))
        r = len(np.intersect1d(sk.f(i), sk.r(j), assume_unique=True))
        if max(f, r) < min_shared:
            call = "?"
            und += 1
        elif f >= min_ratio * max(r, 1) and f > r:
            call = "+"
            plus += 1
        elif r >= min_ratio * max(f, 1) and r > f:
            call = "-"
            minus += 1
        else:
            call = "?"
            und += 1
        if labelled and call != "?" and (i, j) in labels:
            lab_n += 1
            agree += int(labels[(i, j)] == call)
    decided = plus + minus
    return {"dataset": name, "reads": len(seqs), "true_pairs": len(true_pairs), "pairs_checked": len(pairs),
            "plus": plus, "minus": minus, "undecided": und,
            "frac_minus": round(minus / decided, 4) if decided else "",
            "agree_with_labels": round(agree / lab_n, 4) if lab_n else ""}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sjs-repo", default=None, help="clone of the Spectral Jaccard Similarity repository (41 NCTC data sets)")
    ap.add_argument("--datasets", nargs="*", default=None, help="subset of the NCTC data sets")
    ap.add_argument("--labelled", nargs=3, action="append", metavar=("NAME", "FASTA", "GT"), default=[],
                    help="a data set whose ground truth has a strand column (i j a +/-); repeatable")
    ap.add_argument("--k", type=int, default=20)
    ap.add_argument("--min-shared", type=int, default=10)
    ap.add_argument("--min-ratio", type=float, default=2.0, help="shared k-mers on the called strand must be this many times those on the other")
    ap.add_argument("--max-pairs", type=int, default=3000, help="random sample of the true pairs per data set (0 = all)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--procs", type=int, default=2)
    ap.add_argument("--out-csv", default=None)
    a = ap.parse_args()
    jobs = []
    for name, fasta, gt in a.labelled:
        jobs.append((name, fasta, gt, a.k, a.min_shared, a.min_ratio, a.max_pairs, True, a.seed))
    if a.sjs_repo:
        for name in (a.datasets or M.list_datasets(a.sjs_repo)):
            jobs.append((name, os.path.join(a.sjs_repo, "filtered_fasta", name + "_reads.fasta"),
                         os.path.join(a.sjs_repo, "groundTruths", name + "_daligner_ground_truth.txt"),
                         a.k, a.min_shared, a.min_ratio, a.max_pairs, False, a.seed))
    with Pool(a.procs) as pool:
        rows = []
        for r in pool.imap(analyse, jobs):
            rows.append(r)
            print("%-12s reads %5d  true pairs %6d  checked %5d  +%5d  -%5d  ?%4d  frac '-' %s  agree %s" % (
                r["dataset"], r["reads"], r["true_pairs"], r["pairs_checked"], r["plus"], r["minus"], r["undecided"],
                r["frac_minus"], r["agree_with_labels"]), flush=True)
    if a.out_csv:
        os.makedirs(os.path.dirname(os.path.abspath(a.out_csv)), exist_ok=True)
        with open(a.out_csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)


if __name__ == "__main__":
    main()
