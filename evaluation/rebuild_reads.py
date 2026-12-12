#!/usr/bin/env python3
"""Rebuild <set>_reads.fasta (as sequenced) from <set>_fwd_reads.fasta and <set>_reads.tsv (strand column).

Reads on the '-' strand were reverse-complemented in the forward copy, so they are reverse-complemented back.
The result is written to <set>_reads.rebuilt.fasta; nothing is overwritten. If a damaged <set>_reads.fasta exists, the
rebuilt file must start with its exact bytes (the surviving part), otherwise the script says so and exits with 1.

  python3 -I rebuild_reads.py real_reads_out/ecoli_ont_h_w1
"""
import sys

COMP = str.maketrans("ACGTNacgtnRYKMSWBDHVrykmswbdhv", "TGCANtgcanYRMKSWVHDByrmkswvhdb")

def read_fasta(path):
    recs, name, parts = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n").rstrip("\r")
            if line.startswith(">"):
                if name is not None:
                    recs.append((name, "".join(parts)))
                name, parts = line[1:], []
            elif line:
                parts.append(line)
    if name is not None:
        recs.append((name, "".join(parts)))
    return recs

def main():
    base = sys.argv[1]
    fwd = read_fasta(base + "_fwd_reads.fasta")
    strand = {}
    with open(base + "_reads.tsv") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        i_r, i_s = head.index("read"), head.index("strand")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            strand[f[i_r]] = f[i_s]
    out, missing = [], 0
    for name, seq in fwd:
        key = name.split()[0]
        s = strand.get(key)
        if s is None:
            missing += 1
            continue
        if s == "-":
            seq = seq.translate(COMP)[::-1]
        out.append(">%s\n%s\n" % (name, seq))
    text = "".join(out)
    dest = base + "_reads.rebuilt.fasta"
    with open(dest, "w") as fh:
        fh.write(text)
    print("reads in forward copy: %d, rebuilt: %d, not in tsv: %d" % (len(fwd), len(out), missing))
    try:
        old = open(base + "_reads.fasta", "rb").read()
    except FileNotFoundError:
        print("no existing reads file to compare; wrote", dest); return 0
    new = text.encode()
    ok = new.startswith(old)
    print("damaged file: %d bytes, rebuilt: %d bytes, rebuilt starts with the damaged file's exact bytes: %s" % (len(old), len(new), ok))
    if not ok:
        n = next((i for i, (a, b) in enumerate(zip(old, new)) if a != b), min(len(old), len(new)))
        print("first difference at byte", n); return 1
    print("OK. wrote", dest); return 0

if __name__ == "__main__":
    sys.exit(main())
