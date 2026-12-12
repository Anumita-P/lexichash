#!/usr/bin/env python3
"""evaluation/rebuild_reads.py: rebuilds the as-sequenced reads file from the forward copy and the strand column, and refuses
a damaged file that is not a prefix of the result.  python3 -I tests/test_rebuild_reads.py"""
import os, random, subprocess, sys, tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
C = str.maketrans("ACGT", "TGCA")

def main():
    rng = random.Random(3)
    reads = [("r%d" % i, "".join(rng.choice("ACGT") for _ in range(rng.randint(50, 200)))) for i in range(30)]
    strands = [rng.choice("+-") for _ in reads]
    orig = "".join(">%s\n%s\n" % (n, s.translate(C)[::-1] if st == "-" else s) for (n, s), st in zip(reads, strands))
    with tempfile.TemporaryDirectory() as tmp:
        b = os.path.join(tmp, "t")
        open(b + "_fwd_reads.fasta", "w").write("".join(">%s\n%s\n" % r for r in reads))
        open(b + "_reads.tsv", "w").write("read\tcontig\tstart\tend\tstrand\tlength\n" + "".join("%s\t0\t1\t2\t%s\t3\n" % (n, st) for (n, s), st in zip(reads, strands)))
        script = os.path.join(ROOT, "evaluation", "rebuild_reads.py")
        open(b + "_reads.fasta", "w").write(orig[: len(orig) * 6 // 10])      # truncated, as after a stalled copy
        r = subprocess.run([sys.executable, "-I", script, b], capture_output=True, text=True)
        assert r.returncode == 0, r.stdout + r.stderr
        assert open(b + "_reads.rebuilt.fasta").read() == orig, "rebuilt file differs from the original"
        open(b + "_reads.fasta", "w").write("A" + orig[: len(orig) * 6 // 10])  # damaged and not a prefix
        r = subprocess.run([sys.executable, "-I", script, b], capture_output=True, text=True)
        assert r.returncode == 1 and "False" in r.stdout, r.stdout
        os.remove(b + "_reads.fasta")                                          # no old file: still writes the result
        r = subprocess.run([sys.executable, "-I", script, b], capture_output=True, text=True)
        assert r.returncode == 0 and open(b + "_reads.rebuilt.fasta").read() == orig
    print("ALL PASS")

if __name__ == "__main__":
    main()
