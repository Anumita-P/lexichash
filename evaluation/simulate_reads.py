#!/usr/bin/env python3
"""Simulate long reads with PBSIM3 and write exact ground truth, strand included.

Why: all 41 NCTC data sets are essentially single-strand (evaluation/strand_composition.py), and
the Spectral Jaccard Similarity ground truths carry no strand column, so they cannot test the
reverse-complement settings. Only P. falciparum is a real mixed-strand set. Here reads are
sampled from a reference genome, so every read's position and strand is known, and the ground
truth follows from positions alone.

What it writes (PREFIX = --out-prefix):
  PREFIX_reads.fasta.gz         reads as sequenced: PBSIM puts about half of them on each strand
  PREFIX_ground_truth.txt       0-based "i j a strand" (strand '+' same strand, '-' opposite strand),
                                same layout as the NCTC *_daligner_ground_truth.txt files
  PREFIX_fwd_reads.fasta.gz     the SAME reads, each '-' read reverse-complemented back to the
                                reference strand (single-strand control; same indices, same truth)
  PREFIX_fwd_ground_truth.txt   as above, strand column all '+'
  PREFIX_reads.tsv              read, contig, start, end (reference span), strand, length
  PREFIX_truth_summary.json     counts: reads, true pairs at theta >= 0.2, share on opposite strands

Ground truth. For reads i and j with reference spans [s_i, e_i) and [s_j, e_j) the overlap is
o = max(0, min(e_i, e_j) - max(s_i, s_j)). The alignment length written is
a = o * mean(l_i / span_i, l_j / span_j), where l is the read length in the FASTA and span the
reference span, so that lh_eval.load_true_pairs() (theta = a / (l_i + l_j - a) >= 0.2) agrees with
the exact reference-coordinate theta_ref = o / (span_i + span_j - o) up to the indel rate.
Reads on different contigs never overlap. Pairs with theta_ref < --min-write-theta (0.1) are not written.

Usage:
  python3 evaluation/simulate_reads.py --genome ref.fa --out-prefix sim/ecoli_s1 \
      --pbsim /path/to/pbsim --errhmm /path/to/ERRHMM-SEQUEL.model --depth 3 --seed 1
  (--method sample --sample real_reads.fastq trains the length and quality profile on real reads.)
"""
import argparse
import gzip
import json
import os
import subprocess
import sys
import tempfile

COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fastq(path):
    """Yield (name, seq) from a FASTQ file (plain or .gz)."""
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        while True:
            h = fh.readline()
            if not h:
                return
            seq = fh.readline().strip()
            fh.readline()
            fh.readline()
            yield h[1:].split()[0], seq


def read_maf(path):
    """Yield (read_name, ref_start, ref_span, strand) for every alignment block of a PBSIM3 MAF file."""
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        block = []
        for line in fh:
            if line.startswith("a"):
                block = []
            elif line.startswith("s"):
                block.append(line.split())
                if len(block) == 2:
                    ref, rd = block
                    yield rd[1], int(ref[2]), int(ref[3]), rd[4]
                    block = []


def run_pbsim(a, workdir):
    cmd = [a.pbsim, "--strategy", "wgs", "--genome", a.genome, "--depth", str(a.depth),
           "--prefix", os.path.join(workdir, "sd"), "--seed", str(a.seed),
           "--length-min", str(a.length_min), "--length-max", str(a.length_max)]
    if a.method == "errhmm":
        cmd += ["--method", "errhmm", "--errhmm", a.errhmm, "--length-mean", str(a.length_mean),
                "--length-sd", str(a.length_sd), "--accuracy-mean", str(a.accuracy_mean)]
    elif a.method == "qshmm":
        cmd += ["--method", "qshmm", "--qshmm", a.qshmm, "--length-mean", str(a.length_mean),
                "--length-sd", str(a.length_sd), "--accuracy-mean", str(a.accuracy_mean)]
    else:
        cmd += ["--method", "sample", "--sample", a.sample]
    print("running:", " ".join(cmd), flush=True)
    r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if r.returncode != 0:
        sys.exit("pbsim failed:\n" + r.stdout[-2000:])
    return r.stdout


def collect_reads(workdir):
    """All simulated reads in output order: list of dicts with contig, start, end, strand, seq."""
    reads = []
    contig = 0
    while True:
        contig += 1
        fq = os.path.join(workdir, "sd_%04d.fq.gz" % contig)
        maf = os.path.join(workdir, "sd_%04d.maf.gz" % contig)
        if not os.path.exists(fq):
            break
        pos = {name: (st, sp, strand) for name, st, sp, strand in read_maf(maf)}
        for name, seq in read_fastq(fq):
            if name not in pos:
                sys.exit("read %s of %s has no MAF record" % (name, fq))
            st, sp, strand = pos[name]
            reads.append(dict(name="c%d_%s" % (contig, name), contig=contig, start=st, end=st + sp,
                              strand=strand, seq=seq))
    if not reads:
        sys.exit("pbsim produced no reads")
    return reads


def true_pairs(reads, min_write_theta):
    """Pairs with theta_ref >= min_write_theta: (i, j, o, theta_ref, same_strand), i < j (file order)."""
    order = sorted(range(len(reads)), key=lambda i: (reads[i]["contig"], reads[i]["start"]))
    out = []
    for p, i in enumerate(order):
        ri = reads[i]
        for q in range(p + 1, len(order)):
            j = order[q]
            rj = reads[j]
            if rj["contig"] != ri["contig"] or rj["start"] >= ri["end"]:
                break
            o = min(ri["end"], rj["end"]) - max(ri["start"], rj["start"])
            if o <= 0:
                continue
            si, sj = ri["end"] - ri["start"], rj["end"] - rj["start"]
            th = o / (si + sj - o)
            if th >= min_write_theta:
                a, b = (i, j) if i < j else (j, i)
                out.append((a, b, o, th, ri["strand"] == rj["strand"]))
    out.sort()
    return out


def write_fasta(path, reads, seqs):
    with gzip.open(path, "wt") as fh:
        for r, s in zip(reads, seqs):
            fh.write(">%s\n%s\n" % (r["name"], s))


def write_truth(path, reads, pairs, forward_only):
    with open(path, "w") as fh:
        for i, j, o, th, same in pairs:
            li, lj = len(reads[i]["seq"]), len(reads[j]["seq"])
            si, sj = reads[i]["end"] - reads[i]["start"], reads[j]["end"] - reads[j]["start"]
            a = int(round(o * 0.5 * (li / si + lj / sj)))
            fh.write("%d\t%d\t%d\t%s\n" % (i, j, a, "+" if (forward_only or same) else "-"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genome", required=True, help="reference FASTA")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--pbsim", required=True, help="path to the pbsim (PBSIM3) executable")
    ap.add_argument("--method", choices=["errhmm", "qshmm", "sample"], default="errhmm")
    ap.add_argument("--errhmm", help="ERRHMM model file (method errhmm), e.g. ERRHMM-SEQUEL.model")
    ap.add_argument("--qshmm", help="QSHMM model file (method qshmm)")
    ap.add_argument("--sample", help="real FASTQ to sample length and quality from (method sample)")
    ap.add_argument("--depth", type=float, default=3.0,
                    help="coverage; the real evaluation sets are low coverage (P. falciparum: 2000 reads of "
                         "mean 27 kb on a 23 Mb genome, about 2.3x)")
    ap.add_argument("--length-mean", type=float, default=12000)
    ap.add_argument("--length-sd", type=float, default=5000)
    ap.add_argument("--length-min", type=int, default=900)
    ap.add_argument("--length-max", type=int, default=60000)
    ap.add_argument("--accuracy-mean", type=float, default=0.85)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--theta", type=float, default=0.2, help="threshold used for the summary counts")
    ap.add_argument("--min-write-theta", type=float, default=0.1)
    a = ap.parse_args()
    need = {"errhmm": a.errhmm, "qshmm": a.qshmm, "sample": a.sample}[a.method]
    if not need:
        ap.error("--method %s needs --%s" % (a.method, a.method))

    os.makedirs(os.path.dirname(os.path.abspath(a.out_prefix)), exist_ok=True)
    with tempfile.TemporaryDirectory() as wd:
        log = run_pbsim(a, wd)
        reads = collect_reads(wd)
    n = len(reads)
    pairs = true_pairs(reads, a.min_write_theta)

    seqs_mixed = [r["seq"] for r in reads]
    seqs_fwd = [revcomp(r["seq"]) if r["strand"] == "-" else r["seq"] for r in reads]
    write_fasta(a.out_prefix + "_reads.fasta.gz", reads, seqs_mixed)
    write_fasta(a.out_prefix + "_fwd_reads.fasta.gz", reads, seqs_fwd)
    write_truth(a.out_prefix + "_ground_truth.txt", reads, pairs, False)
    write_truth(a.out_prefix + "_fwd_ground_truth.txt", reads, pairs, True)
    with open(a.out_prefix + "_reads.tsv", "w") as fh:
        fh.write("read\tcontig\tstart\tend\tstrand\tlength\n")
        for r in reads:
            fh.write("%s\t%d\t%d\t%d\t%s\t%d\n" % (r["name"], r["contig"], r["start"], r["end"], r["strand"],
                                                   len(r["seq"])))
    true_ = [p for p in pairs if p[3] >= a.theta]
    opp = sum(1 for p in true_ if not p[4])
    summary = dict(genome=os.path.basename(a.genome), seed=a.seed, method=a.method, depth=a.depth,
                   n_reads=n, mean_read_length=sum(len(r["seq"]) for r in reads) / n,
                   frac_reads_on_minus_strand=sum(r["strand"] == "-" for r in reads) / n,
                   theta=a.theta, n_true_pairs=len(true_), n_true_pairs_opposite_strand=opp,
                   frac_true_pairs_opposite_strand=(opp / len(true_)) if true_ else None)
    with open(a.out_prefix + "_truth_summary.json", "w") as fh:
        json.dump(summary, fh, indent=1)
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
