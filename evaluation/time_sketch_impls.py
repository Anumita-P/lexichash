#!/usr/bin/env python3
"""Batch 38: time the four sketch implementations of the C++ program and, in the same session, Mash and minimap2.

Same procedure as the baseline timings of batch 34 (os.wait4 on the process; wall, CPU and peak memory; one thread; no reverse
complements; alpha 5; min/max match 14/32; mask seed 1; Mash k = 12 with sketch + dist both counted; minimap2 ava-pb). Each data set
runs every method once, one after the other, so all methods see the same machine state. Resumable per data set.

  python3 evaluation/time_sketch_impls.py --cpp-bin ./lexichash --mash mash --minimap2 minimap2 --out t.csv --fasta a.fasta ...
"""
import argparse
import csv
import os
import re
import subprocess
import sys
import tempfile
import time


def timed(cmd, stdout_path=None):
    out = open(stdout_path, "w") if stdout_path else subprocess.DEVNULL
    t0 = time.time()
    p = subprocess.Popen(cmd, stdout=out, stderr=subprocess.PIPE)
    _, status, ru = os.wait4(p.pid, 0)
    wall = time.time() - t0
    if stdout_path:
        out.close()
    err = p.stderr.read().decode(errors="replace")
    p.stderr.close()
    if os.waitstatus_to_exitcode(status) != 0:
        raise RuntimeError("command failed: %s\n%s" % (" ".join(cmd), err[-600:]))
    rss = ru.ru_maxrss / (1024.0 * 1024.0 if sys.platform == "darwin" else 1024.0)
    return wall, ru.ru_utime + ru.ru_stime, rss


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--cpp-bin", required=True)
    ap.add_argument("--mash", default="mash")
    ap.add_argument("--minimap2", default="minimap2")
    ap.add_argument("--impl", nargs="+", default=["ref", "fast", "bitmap", "sa"])
    ap.add_argument("--n-hash", nargs="+", type=int, default=[100, 500])
    ap.add_argument("--out", required=True)
    ap.add_argument("--fasta", nargs="+", required=True)
    ap.add_argument("--skip-baselines", action="store_true",
                    help="batch 39: time only the LexicHash implementations (no Mash, no minimap2)")
    a = ap.parse_args()
    done = set()
    if os.path.exists(a.out):
        with open(a.out) as fh:
            done = {r["dataset"] for r in csv.DictReader(fh)}
    fields = ["dataset", "method", "n_hash", "threads", "wall_s", "cpu_s", "maxrss_mb", "sketch_ms"]
    new = not os.path.exists(a.out)
    with open(a.out, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        if new:
            w.writeheader()
        for f in a.fasta:
            name = os.path.basename(f).split("_")[0].split(".")[0]
            if name in done:
                continue
            rows = []
            with tempfile.TemporaryDirectory() as wd:
                for h in a.n_hash:
                    mf = os.path.join(wd, "masks%d.txt" % h)
                    for impl in a.impl:
                        o = os.path.join(wd, "%s_%d" % (impl, h))
                        os.makedirs(o)
                        cmd = [a.cpp_bin, "--out", o, "--fasta", f, "--n_hash", str(h), "--alpha", "5", "--n_cpu", "1", "--max_k",
                               "32", "--min_k", "14", "--seed", "1", "--mask_file", mf, "--no_rc", "--sketch_impl", impl]
                        log = os.path.join(o, "stdout.txt")
                        wall, cpu, rss = timed(cmd, log)
                        # batch 39: also the program's own "Sketching took" time (sketch phase only)
                        m = re.search(r"Sketching took:\s*(\d+)\s*ms", open(log).read())
                        rows.append(dict(dataset=name, method="LexicHash C++ (%s)" % impl, n_hash=h, threads=1, wall_s=round(wall, 3),
                                         cpu_s=round(cpu, 3), maxrss_mb=round(rss, 1), sketch_ms=int(m.group(1)) if m else ""))
                    if a.skip_baselines:
                        continue
                    base = os.path.join(wd, "m%d" % h)
                    w1, c1, m1 = timed([a.mash, "sketch", "-n", "-i", "-k", "12", "-s", str(h), "-p", "1", "-o", base, f])
                    w2, c2, m2 = timed([a.mash, "dist", "-p", "1", base + ".msh", base + ".msh"], os.path.join(wd, "dist.tsv"))
                    rows.append(dict(dataset=name, method="Mash k=12", n_hash=h, threads=1, wall_s=round(w1 + w2, 3),
                                     cpu_s=round(c1 + c2, 3), maxrss_mb=round(max(m1, m2), 1)))
                if a.skip_baselines:
                    w.writerows(rows)
                    fh.flush()
                    print(name, " ".join("%s/%s=%.2fs" % (r["method"].split("(")[-1].rstrip(")"), r["n_hash"], r["wall_s"]) for r in rows),
                          flush=True)
                    continue
                wall, cpu, rss = timed([a.minimap2, "-x", "ava-pb", "-t", "1", f, f], os.path.join(wd, "mm.paf"))
                rows.append(dict(dataset=name, method="minimap2 ava-pb", n_hash=0, threads=1, wall_s=round(wall, 3), cpu_s=round(cpu, 3),
                                 maxrss_mb=round(rss, 1)))
            w.writerows(rows)
            fh.flush()
            print(name, " ".join("%s/%s=%.1fs" % (r["method"].split("(")[-1].rstrip(")"), r["n_hash"], r["wall_s"]) for r in rows),
                  flush=True)


if __name__ == "__main__":
    main()
