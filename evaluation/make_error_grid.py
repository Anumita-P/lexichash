#!/usr/bin/env python3
"""Build the simulated data sets of experiments E2 and E3 (batch 31) and write a manifest for reduction_study.py.

  python3 evaluation/make_error_grid.py --design e2 --out-dir sim_e2 [--genome ecoli.fa] [--full]
  python3 evaluation/make_error_grid.py --design e3 --out-dir sim_e3 [--genome ecoli.fa] [--full]
  python3 evaluation/reduction_study.py run --cpp-bin ./lexichash --manifest sim_e2/manifest.tsv --out-dir sim_e2/results --modes raw --seeds 1 2

  e4  data for the edit-tolerant match (tolerant_match.py):  e in {0.05, 0.15} x substitution share in {0.2, 1.0}
      (--full: e in {0.05, 0.10, 0.15, 0.20}, 3 simulation seeds)

Designs (the sandbox size is the default; --full is the cluster size):
  e2  error TYPE at fixed total error, no reductions needed:   e in {0.05, 0.10, 0.15}  x  substitution share in {0, 0.5, 1}
      (--full: e in {0.02, 0.05, 0.10, 0.15, 0.20} x share in {0, 0.2, 0.5, 1}, 3 simulation seeds)
  e3  homopolymer share q of the indels at e = 0.10, substitution share 0.2:   q in {0, 0.5, 0.8}, 3 simulation seeds
      (--full: e in {0.05, 0.10, 0.15} x q in {0, 0.5, 0.8})
Without --genome a random 50% GC genome of 1.2 Mb is used (no repeats); with --genome a 1.2 Mb window of that genome is used
(a different window for every simulation seed).
"""
import argparse
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def design(name, full):
    cells = []
    if name == "e2":
        errs, shares, sims = ([0.02, 0.05, 0.10, 0.15, 0.20], [0.0, 0.2, 0.5, 1.0], [1, 2, 3]) if full else ([0.05, 0.10, 0.15], [0.0, 0.5, 1.0], [1])
        for e in errs:
            for s in shares:
                for sim in sims:
                    cells.append((e, s, 0.0, sim, "sim_e2"))
    elif name == "e3":
        errs = [0.05, 0.10, 0.15] if full else [0.10]
        for e in errs:
            for q in [0.0, 0.5, 0.8]:
                for sim in [1, 2, 3]:
                    cells.append((e, 0.2, q, sim, "sim_q%d" % round(100 * q)))
    elif name == "e4":
        errs, sims = ([0.05, 0.10, 0.15, 0.20], [1, 2, 3]) if full else ([0.05, 0.15], [1])
        for e in errs:
            for sh in [0.2, 1.0]:
                for sim in sims:
                    cells.append((e, sh, 0.0, sim, "sim_e4"))
    else:
        raise SystemExit("unknown design " + name)
    return cells


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--design", required=True, choices=["e2", "e3", "e4"])
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--genome", default=None)
    ap.add_argument("--full", action="store_true")
    ap.add_argument("--n-reads", type=int, default=1000)
    ap.add_argument("--sim-seeds", type=int, nargs="+", default=None, help="only these simulation seeds (to split a design over several jobs)")
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)
    man = []
    for e, s, q, sim, group in design(a.design, a.full):
        if a.sim_seeds and sim not in a.sim_seeds:
            continue
        label = "e%02d_s%03d_q%03d_r%d" % (round(100 * e), round(100 * s), round(100 * q), sim)
        prefix = os.path.join(a.out_dir, label)
        if not os.path.exists(prefix + "_ground_truth.txt"):
            cmd = [sys.executable, os.path.join(HERE, "simulate_error_grid.py"), "--error", str(e), "--sub-share", str(s), "--hp-share", str(q),
                   "--seed", str(sim), "--genome-seed", str(sim), "--n-reads", str(a.n_reads), "--out-prefix", prefix]
            cmd += ["--genome", a.genome] if a.genome else ["--random-genome", "1200000"]
            subprocess.run(cmd, check=True)
        man.append("%s\t%s\t%s\t%s" % (label, os.path.abspath(prefix + "_reads.fasta"), os.path.abspath(prefix + "_ground_truth.txt"), group))
    open(os.path.join(a.out_dir, "manifest.tsv"), "w").write("\n".join(man) + "\n")
    print("wrote %d data sets and %s" % (len(man), os.path.join(a.out_dir, "manifest.tsv")))


if __name__ == "__main__":
    main()
