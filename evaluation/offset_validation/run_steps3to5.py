"""Drivers for steps 3-5 of PLAN_offset_validation.md (Addenda 1-4).

  python3 run_steps3to5.py nctc    --sjs ... --work ... --step2 ... --out ...
  python3 run_steps3to5.py sim     --sjs ... --step2 ... --simdir ... --bin ... --out ...
  python3 run_steps3to5.py ecoli   --ecoli <real_reads_out dir> --simdir ... --bin ... --out ...
  python3 run_steps3to5.py malaria --pf-reads ... --pf-truth ... --pf-paf ... --simdir ... --bin ... --out ...
"""
import argparse, csv, gzip, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
import ovlib as O  # noqa: E402
import step3_ref as S3  # noqa: E402
import lh_eval as E  # noqa: E402

SEEDS = [1, 2, 3]
ECOLI = ["ecoli_hifi_w1", "ecoli_hifi_w2", "ecoli_hifi_w3", "ecoli_ont_w1", "ecoli_ont_w2", "ecoli_ont_w3"]


def available(step2):
    return [r["dataset"] for r in csv.DictReader(open(os.path.join(step2, "gate.tsv")), delimiter="\t") if r["status"] == "available"]


def nctc(a):
    rows3, strata = [], []
    gate = {r["dataset"]: r for r in csv.DictReader(open(os.path.join(a.step2, "gate.tsv")), delimiter="\t")}
    for ds in available(a.step2):
        fa = os.path.join(a.sjs, "filtered_fasta", ds + "_reads.fasta")
        share, longest = O.repeat_stats(os.path.join(a.step2, "assemblies", ds + ".fna.gz"))
        for s in SEEDS:
            d = os.path.join(a.work, ds, "s%d" % s)
            L = np.fromfile(os.path.join(d, "len.bin"), np.int32).astype(np.int64)
            P, prim = S3.placements_for("paf", os.path.join(a.step2, "maps", ds + ".paf.gz"), fa, L)
            U = O.unique_reads(P)
            if s == SEEDS[0]:
                opp, npairs = S3.opposite_strand_share(P, U)
                strata.append(dict(dataset=ds, error_rate=1 - float(gate[ds]["median_primary_identity"]), repeat_share_32mers=share,
                                   longest_exact_repeat=longest, assembly_length=gate[ds]["assembly_length"],
                                   assembly_sequences=gate[ds]["assembly_sequences"], reads_placed=len(P), reads_unique=len(U),
                                   opposite_strand_share_overlapping_unique_pairs=opp, overlapping_unique_pairs=npairs))
            rows3.extend(S3.analyse_ref_run(ds, s, d, P, prim))
            print(ds, s, flush=True)
    os.makedirs(a.out, exist_ok=True)
    S3.write_rows(os.path.join(a.out, "step3_nctc_per_dataset_seed_gap.csv"), rows3)
    S3.write_rows(os.path.join(a.out, "step3_nctc_strata.csv"), strata)


def read_fasta_seqs(path):
    op = gzip.open if path.endswith(".gz") else open
    seqs, name, cur = {}, None, []
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(cur)
                name, cur = line[1:].split()[0], []
            else:
                cur.append(line.strip().upper())
    if name is not None:
        seqs[name] = "".join(cur)
    return seqs


COMP = str.maketrans("ACGTN", "TGCAN")


def simulate(ref, lengths, out_fa, out_tsv, seed=1):
    """Addendum 3, step 4: error-free reads, real lengths in random order, uniform start within a contig, strand 50/50."""
    rng = np.random.default_rng(seed)
    contigs = read_fasta_seqs(ref)
    names = list(contigs)
    clen = np.array([len(contigs[c]) for c in names])
    lengths = rng.permutation(lengths)
    with open(out_fa, "w") as fa, open(out_tsv, "w") as tv:
        tv.write("read\tcontig\tstart\tend\tstrand\tlength\n")
        i = 0
        for Lr in lengths:
            while True:
                w = np.maximum(clen - Lr + 1, 0).astype(float)
                if w.sum() == 0:
                    Lr = int(rng.choice(lengths))  # longer than every contig: replaced by another real length
                    continue
                c = rng.choice(len(names), p=w / w.sum())
                st = int(rng.integers(0, clen[c] - Lr + 1))
                break
            s = contigs[names[c]][st:st + Lr]
            if "N" in s:
                continue
            strand = "+" if rng.random() < 0.5 else "-"
            if strand == "-":
                s = s.translate(COMP)[::-1]
            fa.write(">sim%d\n%s\n" % (i, s))
            tv.write("sim%d\t%s\t%d\t%d\t%s\t%d\n" % (i, names[c], st, st + Lr, strand, Lr))
            i += 1


def sim(a):
    rows1, rows3 = [], []
    for ds in available(a.step2):
        dd = os.path.join(a.simdir, ds)
        os.makedirs(dd, exist_ok=True)
        fa, tsv = os.path.join(dd, "reads.fasta"), os.path.join(dd, "reads.tsv")
        if not os.path.exists(tsv):
            real = read_fasta_seqs(os.path.join(a.sjs, "filtered_fasta", ds + "_reads.fasta"))
            simulate(os.path.join(a.step2, "assemblies", ds + ".fna.gz"), np.array([len(v) for v in real.values()]), fa, tsv)
        for s in SEEDS:
            S3.run_generic(a.bin, fa, os.path.join(dd, "s%d" % s), s)
        S3.analyse_set("sim_" + ds, fa, dd, SEEDS, "tsv", tsv, rows1, rows3)
    os.makedirs(a.out, exist_ok=True)
    S3.write_rows(os.path.join(a.out, "step4_sim_step1metrics.csv"), rows1)
    S3.write_rows(os.path.join(a.out, "step4_sim_step3metrics.csv"), rows3)


def ecoli(a):
    rows1, rows3 = [], []
    for nm in ECOLI:
        fa = os.path.join(a.ecoli, nm + "_reads.fasta")
        tsv = os.path.join(a.ecoli, nm + "_reads.tsv")
        dd = os.path.join(a.simdir, nm)
        for s in SEEDS:
            S3.run_generic(a.bin, fa, os.path.join(dd, "s%d" % s), s)
        S3.analyse_set(nm, fa, dd, SEEDS, "tsv", tsv, rows1, rows3)
    os.makedirs(a.out, exist_ok=True)
    S3.write_rows(os.path.join(a.out, "step4_ecoli_step1metrics.csv"), rows1)
    S3.write_rows(os.path.join(a.out, "step4_ecoli_step3metrics.csv"), rows3)


def malaria(a):
    rows1, rows3 = [], []
    dd = os.path.join(a.simdir, "pfalciparum")
    for s in SEEDS:
        S3.run_generic(a.bin, a.pf_reads, os.path.join(dd, "s%d" % s), s)
    tp = E.load_true_pairs(a.pf_truth, E.read_lengths(a.pf_reads))
    S3.analyse_set("pfalciparum", a.pf_reads, dd, SEEDS, "paf", a.pf_paf, rows1, rows3, true_pairs=tp)
    L = np.fromfile(os.path.join(dd, "s1", "len.bin"), np.int32).astype(np.int64)
    P, prim = S3.placements_for("paf", a.pf_paf, a.pf_reads, L)
    U = O.unique_reads(P)
    opp, npairs = S3.opposite_strand_share(P, U)
    share, longest = O.repeat_stats(a.pf_ref)
    idents = list(prim.values())
    strata = [dict(dataset="pfalciparum", error_rate=1 - float(np.median(idents)), repeat_share_32mers=share,
                   longest_exact_repeat=longest, reads_placed=len(P), reads_unique=len(U),
                   opposite_strand_share_overlapping_unique_pairs=opp, overlapping_unique_pairs=npairs)]
    os.makedirs(a.out, exist_ok=True)
    S3.write_rows(os.path.join(a.out, "step5_malaria_step1metrics.csv"), rows1)
    S3.write_rows(os.path.join(a.out, "step5_malaria_step3metrics.csv"), rows3)
    S3.write_rows(os.path.join(a.out, "step5_malaria_strata.csv"), strata)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["nctc", "sim", "ecoli", "malaria"])
    for opt in ("--sjs", "--work", "--step2", "--out", "--simdir", "--bin", "--ecoli", "--pf-reads", "--pf-truth", "--pf-paf", "--pf-ref"):
        ap.add_argument(opt)
    a = ap.parse_args()
    {"nctc": nctc, "sim": sim, "ecoli": ecoli, "malaria": malaria}[a.cmd](a)
