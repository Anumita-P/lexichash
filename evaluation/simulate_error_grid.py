#!/usr/bin/env python3
"""Forward-strand long reads with a controlled error model and exact ground truth (batch 31, experiments E2 and E3).

Reads are cut from a window of a genome (or from a random genome) and mutated with evaluation/error_model.py, which lets the
total error rate, the substitution share and the homopolymer share of the indels be set independently. PBSIM3 cannot do that.
All reads are on the reference strand, so the data are single-strand sets (run scorer_ablation.py with the default
--rc-seeds none, i.e. the no_rc setting).

Writes (PREFIX = --out-prefix):
  PREFIX_reads.fasta           reads, 0-based order = read number
  PREFIX_ground_truth.txt      "i j a +" for every pair with reference-coordinate theta >= 0.1; a = o * mean(l/span) so that
                               lh_eval.load_true_pairs() (theta = a / (l_i + l_j - a) >= 0.2) agrees with the reference theta
                               o / (span_i + span_j - o) up to the indel rate (same convention as simulate_reads.py)
  PREFIX_reads.tsv             read, start, end (window coordinates), span, length
  PREFIX_truth_summary.json    parameters, reads, true pairs at theta >= 0.2, partners per read, window

Window: the window keeps the read density (reads per base) of a small genome, so a large real genome gives the same number of
true partners per read as a 1 Mb genome while keeping its sequence content (repeats, GC). Default window 1.2 Mb.

Usage:
  python3 evaluation/simulate_error_grid.py --random-genome 1200000 --genome-seed 1 --error 0.10 --sub-share 0.2 \
      --hp-share 0.5 --n-reads 1000 --seed 1 --out-prefix sim/g_e10_s20_q50_s1
  python3 evaluation/simulate_error_grid.py --genome ecoli.fa --window-length 1200000 ...
"""
import argparse
import gzip
import json
import os

import numpy as np

import error_model as M


def read_fasta(path):
    op = gzip.open if path.endswith(".gz") else open
    name, parts, out = None, [], []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(parts)))
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip().upper())
    if name is not None:
        out.append((name, "".join(parts)))
    return out


def truth_pairs(start, span, length, min_theta=0.1):
    """(i, j, a, theta_ref) for all i < j with reference theta >= min_theta."""
    s, e = start.astype(np.float64), (start + span).astype(np.float64)
    o = np.minimum(e[:, None], e[None, :]) - np.maximum(s[:, None], s[None, :])
    o = np.clip(o, 0, None)
    theta = o / (span[:, None] + span[None, :] - o)
    ratio = length / span
    a = o * (ratio[:, None] + ratio[None, :]) / 2.0
    iu, ju = np.triu_indices(len(start), k=1)
    keep = theta[iu, ju] >= min_theta
    return iu[keep], ju[keep], a[iu, ju][keep], theta[iu, ju][keep]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--genome", help="reference FASTA (the window is cut from its longest contig)")
    g.add_argument("--random-genome", type=int, help="length of a random 50%% GC genome (no repeats)")
    ap.add_argument("--genome-seed", type=int, default=1)
    ap.add_argument("--window-length", type=int, default=1200000)
    ap.add_argument("--n-reads", type=int, default=1000)
    ap.add_argument("--mean-length", type=float, default=9000.0)
    ap.add_argument("--min-length", type=int, default=2000)
    ap.add_argument("--max-length", type=int, default=40000)
    ap.add_argument("--error", type=float, required=True, help="total error rate per base")
    ap.add_argument("--sub-share", type=float, required=True, help="share of error events that are substitutions")
    ap.add_argument("--hp-share", type=float, default=0.0, help="share of the indels that are homopolymer run-length errors")
    ap.add_argument("--seed", type=int, default=1, help="read-simulation seed")
    ap.add_argument("--out-prefix", required=True)
    a = ap.parse_args()

    grng = np.random.default_rng(a.genome_seed)
    if a.random_genome:
        ref = M.random_sequence(a.random_genome, grng)
        wstart = 0
    else:
        contigs = read_fasta(a.genome)
        contig = max(contigs, key=lambda c: len(c[1]))[1]
        ref = M.encode(contig)
        wstart = int(grng.integers(0, max(1, len(ref) - a.window_length)))
    window = ref[wstart:wstart + a.window_length]
    W = len(window)

    rng = np.random.default_rng(a.seed)
    shape = 3.5
    span = np.clip(rng.gamma(shape, a.mean_length / shape, size=a.n_reads), a.min_length, min(a.max_length, W - 1)).astype(np.int64)
    start = (rng.random(a.n_reads) * (W - span)).astype(np.int64)
    reads, length = [], np.zeros(a.n_reads, dtype=np.int64)
    for k in range(a.n_reads):
        r = M.mutate(window[start[k]:start[k] + span[k]], a.error, a.sub_share, rng, a.hp_share)
        reads.append(r)
        length[k] = len(r)

    os.makedirs(os.path.dirname(os.path.abspath(a.out_prefix)), exist_ok=True)
    with open(a.out_prefix + "_reads.fasta", "w") as fh:
        for k, r in enumerate(reads):
            fh.write(">r%d\n%s\n" % (k, M.decode(r)))
    iu, ju, al, th = truth_pairs(start, span, length.astype(np.float64))
    with open(a.out_prefix + "_ground_truth.txt", "w") as fh:
        for i, j, x in zip(iu, ju, al):
            fh.write("%d %d %.1f +\n" % (i, j, x))
    with open(a.out_prefix + "_reads.tsv", "w") as fh:
        fh.write("read\tstart\tend\tspan\tlength\n")
        for k in range(a.n_reads):
            fh.write("r%d\t%d\t%d\t%d\t%d\n" % (k, start[k], start[k] + span[k], span[k], length[k]))
    n_true = int((th >= 0.2).sum())
    partners = np.zeros(a.n_reads)
    np.add.at(partners, iu[th >= 0.2], 1)
    np.add.at(partners, ju[th >= 0.2], 1)
    summ = dict(error=a.error, sub_share=a.sub_share, hp_share=a.hp_share, seed=a.seed, genome_seed=a.genome_seed,
                genome=a.genome or "random:%d" % a.random_genome, window_start=int(wstart), window_length=int(W), reads=a.n_reads,
                mean_read_length=float(length.mean()), true_pairs_theta02=n_true, partners_per_read=float(2 * n_true / a.n_reads),
                reads_without_partner=int((partners == 0).sum()))
    json.dump(summ, open(a.out_prefix + "_truth_summary.json", "w"), indent=1)
    print("%s: %d reads, mean length %.0f, %d true pairs (theta >= 0.2), %.2f partners per read, %d without partner"
          % (os.path.basename(a.out_prefix), a.n_reads, length.mean(), n_true, 2 * n_true / a.n_reads, (partners == 0).sum()))


if __name__ == "__main__":
    main()
