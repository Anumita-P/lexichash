#!/usr/bin/env python3
"""Convert the DALIGNER ground truths of the Spectral Jaccard Similarity repository to the LexicHash format.

github.com/TavorB/spectral_jaccard_similarity has, for 41 NCTC data sets, filtered_fasta/<name>_reads.fasta and
groundTruths/<name>_daligner_ground_truth.txt with 5 columns  i j a len_i len_j  and 1-BASED read numbers.
evaluation/lh_eval.py expects 0-based  i j a +  lines (checked on NCTC1080: an exact shift by one).

  python3 evaluation/prepare_nctc.py --sjs-repo ~/sjs --out-dir results/multi_nctc/gt [--datasets NCTC1080 ...]

Writes <out-dir>/<name>.txt for each data set and prints a table (reads, mean length, GC, true pairs at theta 0.2).
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lh_eval as E  # noqa: E402
import multi_dataset_eval as M  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sjs-repo", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--datasets", nargs="*", default=None)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    names = a.datasets or M.list_datasets(a.sjs_repo)
    print("data set\treads\tmean_len\tGC\ttrue_pairs")
    for name in names:
        fasta = os.path.join(a.sjs_repo, "filtered_fasta", name + "_reads.fasta")
        src = os.path.join(a.sjs_repo, "groundTruths", name + "_daligner_ground_truth.txt")
        if not (os.path.exists(fasta) and os.path.exists(src)):
            print("%s\tMISSING (reads or ground truth not found)" % name)
            continue
        dst = os.path.join(a.out_dir, name + ".txt")
        M.convert_gt(src, dst)
        n_reads, mean_len, gc = M.fasta_stats(fasta)
        n_true = len(E.load_true_pairs(dst, E.read_lengths(fasta)))
        print("%s\t%d\t%.0f\t%.2f\t%d" % (name, n_reads, mean_len, gc, n_true))


if __name__ == "__main__":
    main()
