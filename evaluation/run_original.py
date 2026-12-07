#!/usr/bin/env python3
"""Run the ORIGINAL LexicHash authors' code, unmodified, and score its output with the shared evaluation.

The code is the upstream repository github.com/gcgreenberg/LexicHash at commit 39eb919 ("Update MinHash.py"), checked out
untouched in --upstream DIR (it is NOT the copy in LexicHash-main/ of this repository, whose LexicHash.py differs from upstream).
Both methods of the authors are run through their own entry point:

  python3 DIR/run_module.py --out <tmp> --fasta reads.fasta --method lexichash --n_hash H --no_rc --n_cpu T
  python3 DIR/run_module.py --out <tmp> --fasta reads.fasta --method minhash --k K --n_hash H --no_rc --n_cpu T

This script only reads the alignment file they write (aln_*.tsv: id1, id2, score, strand). The read numbers in that file are
1-based for LexicHash and 0-based for MinHash; this follows from their write_overlaps functions (LexicHash.py writes id+1 with the
comment "# 1 indexed", MinHash.py writes the ids as they are) and was checked on NCTC1080 (the other choice gives AUPRC 0.008).
--no_rc: the NCTC DALIGNER ground truth lists same-strand overlaps only (the paper's own runs added reverse complements).
Metrics: all C(n, 2) pairs, theta >= 0.2 (evaluation/lh_eval.py), pool top_5n, set precision/recall; wall/CPU time and peak
memory of the authors' process (os.wait4). The masks/hash functions of the original code are drawn without a fixed seed, so
repeated runs differ slightly; --repeats runs each setting several times.

  python3 evaluation/run_original.py --upstream ~/LexicHash_upstream --fasta reads.fasta --gt gt.txt --name NCTC1080 \
      [--lexichash-hashes 100 500] [--minhash-hashes 100] [--minhash-ks 7 8 9 10 11 12 13 14 15 16] [--threads 8] \
      [--repeats 1] --out results/baselines/original/NCTC1080.csv
The MinHash k range 7-16 is the one the LexicHash paper used (the MHAP default range).
"""
import argparse
import csv
import glob
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lh_eval as E  # noqa: E402
from baseline_minimap2 import timed, metric_rows  # noqa: E402

UPSTREAM_COMMIT = "39eb919"


def upstream_commit(d):
    try:
        return subprocess.run(["git", "-C", d, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip() or "unknown"
    except OSError:
        return "unknown"


def read_aln(path, one_based):
    sc = {}
    off = 1 if one_based else 0
    with open(path) as fh:
        for line in fh:
            p = line.split()
            if len(p) < 3:
                continue
            i, j = int(p[0]) - off, int(p[1]) - off
            if i == j:
                continue
            k = (i, j) if i < j else (j, i)
            v = float(p[2])
            if v > sc.get(k, 0.0):
                sc[k] = v
    return sc


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--upstream", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--gt", required=True)
    ap.add_argument("--name", required=True)
    ap.add_argument("--lexichash-hashes", nargs="*", type=int, default=[100, 500])
    ap.add_argument("--minhash-hashes", nargs="*", type=int, default=[100])
    ap.add_argument("--minhash-ks", nargs="*", type=int, default=list(range(7, 17)))
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--repeats", type=int, default=1)
    ap.add_argument("--python", default=sys.executable)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    commit = upstream_commit(a.upstream)
    if not commit.startswith(UPSTREAM_COMMIT):
        print("WARNING: upstream checkout is at %s, expected %s" % (commit, UPSTREAM_COMMIT), file=sys.stderr)
    lens = E.read_lengths(a.fasta)
    n = len(lens)
    y = E.true_pair_labels(E.load_true_pairs(a.gt, lens), n)
    jobs = [("lexichash", h, None) for h in a.lexichash_hashes] + [("minhash", h, k) for h in a.minhash_hashes for k in a.minhash_ks]
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    done = set()
    if os.path.exists(a.out):
        with open(a.out) as fh:
            for r in csv.DictReader(fh):
                done.add((r["method"], r["n_hash"], r["k"], r["repeat"]))
    for rep in range(1, a.repeats + 1):
        for method, h, k in jobs:
            key = ("original " + method, str(h), "" if k is None else str(k), str(rep))
            if key in done:
                continue
            with tempfile.TemporaryDirectory() as wd:
                cmd = [a.python, os.path.join(a.upstream, "run_module.py"), "--out", wd, "--fasta", a.fasta, "--method", method,
                       "--n_hash", str(h), "--no_rc", "--n_cpu", str(a.threads)]
                if k is not None:
                    cmd += ["--k", str(k)]
                wall, cpu, rss = timed(cmd)
                alns = glob.glob(os.path.join(wd, "aln_*.tsv"))
                if len(alns) != 1:
                    raise RuntimeError("expected one aln_*.tsv in %s, found %s" % (wd, alns))
                sc = read_aln(alns[0], one_based=(method == "lexichash"))
            rows = []
            for pool, m in metric_rows(sc, y, n):
                rows.append(dict(dataset=a.name, method="original " + method, n_hash=h, k="" if k is None else k, repeat=rep,
                                 pool=pool, upstream_commit=commit, threads=a.threads, wall_s=round(wall, 3), cpu_s=round(cpu, 3),
                                 maxrss_mb=round(rss, 1), n_reads=n, **m))
            new = not os.path.exists(a.out)
            with open(a.out, "a", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
                if new:
                    w.writeheader()
                w.writerows(rows)
            print("%s %s H=%d k=%s rep=%d auprc=%.3f wall=%.1fs" % (a.name, method, h, "-" if k is None else k, rep, rows[0]["auprc"], wall),
                  flush=True)


if __name__ == "__main__":
    main()
