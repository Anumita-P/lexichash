#!/usr/bin/env python3
"""Turn real long reads (PacBio HiFi, Nanopore) into LexicHash evaluation sets with reference-based truth.

Why: every NCTC set is Sequel CLR and all but P. falciparum are single-strand; the PBSIM sets are
simulated. This script builds test sets from real HiFi / ONT reads of a genome that has a finished
reference (E. coli K-12 MG1655 here), so the same evaluation can be run on a different read type,
different read lengths and a different error profile.

What it does
  1. reads FASTA / FASTQ (plain or .gz) or an unaligned BAM (needs `pip install pysam`);
  2. maps every read to the reference with minimap2 (mappy), preset map-hifi or map-ont;
  3. keeps a read only if it maps uniquely: best hit MAPQ >= --min-mapq, the hit covers >= --min-qcov
     of the read, and no second hit covers >= 0.2 of the read (chimeras and repeats are dropped);
  4. cuts --n-windows windows out of the largest contig and thins the reads that START in a window to
     --depth coverage (random, seeded), so about --n-reads reads remain per window and every read has
     several overlaps, like the ~1000-read NCTC sets;
  5. writes, per window NAME = PREFIX_wK, in the layout of the other evaluation sets:
       OUTDIR/NAME_reads.fasta       reads as sequenced (mixed strands), read index = order in file
       OUTDIR/NAME.txt               0-based "i j a strand" truth, same file layout and a-formula as
                                     simulate_reads.py (lh_eval.load_true_pairs reads it unchanged)
       OUTDIR/NAME_fwd_reads.fasta   the same reads, '-' reads reverse-complemented to the reference strand
       OUTDIR/NAME_fwd.txt           truth for that file (strand column all '+')
       OUTDIR/NAME_reads.tsv         read, contig, start, end, strand, length
       OUTDIR/NAME_summary.json      counts, drop reasons, depth, true pairs, strand mix

Truth: two reads are a true pair when their reference intervals overlap by o and
theta_ref = o / (span_i + span_j - o) >= 0.2 (the same interval logic as simulate_reads.py, which the
original paper's P. falciparum truth also follows). The mapping coordinates carry about 1% error, so
only pairs within a few tens of bp of the threshold can flip.

Usage:
  python3 evaluation/prepare_long_reads.py --reads hifi.bam --ref ecoli_k12.fna --read-type hifi \
      --out-prefix real/ecoli_hifi --n-windows 3 --n-reads 1000 --depth 10
  python3 evaluation/prepare_long_reads.py --reads Loman_E.coli_MAP006-1_2D_50x.fasta --ref ecoli_k12.fna \
      --read-type ont --out-prefix real/ecoli_ont_loman
"""
import argparse
import gzip
import json
import os
import random
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from simulate_reads import revcomp, true_pairs, write_truth  # noqa: E402

PRESETS = {"hifi": "map-hifi", "ont": "map-ont", "clr": "map-pb"}

_ALN = None


def _init_worker(ref, preset):
    global _ALN
    import mappy
    _ALN = mappy.Aligner(ref, preset=preset)
    if not _ALN:
        sys.exit("could not build the index for " + ref)


def classify(item, min_mapq=20, min_qcov=0.8, second_cov=0.2):
    """Map one read. Returns (name, None | dict(contig, start, end, strand), reason); the sequence is not sent back."""
    name, seq = item
    hits = list(_ALN.map(seq))
    if not hits:
        return name, None, "unmapped"
    n = len(seq)
    cov = lambda h: (h.q_en - h.q_st) / n
    hits.sort(key=lambda h: -(h.q_en - h.q_st))
    best = hits[0]
    if any(cov(h) >= second_cov for h in hits[1:]):
        return name, None, "multi_hit"
    if best.mapq < min_mapq:
        return name, None, "low_mapq"
    if cov(best) < min_qcov:
        return name, None, "low_query_coverage"
    return name, dict(contig=best.ctg, start=best.r_st, end=best.r_en,
                      strand="+" if best.strand == 1 else "-"), "ok"


def read_sequences(path):
    """Yield (name, seq) from FASTA/FASTQ (plain or .gz) or an unaligned BAM."""
    if path.endswith(".bam"):
        try:
            import pysam
        except ImportError:
            sys.exit("BAM input needs pysam: pip install pysam   (or: samtools fasta in.bam > reads.fasta)")
        with pysam.AlignmentFile(path, "rb", check_sq=False) as bam:
            for r in bam.fetch(until_eof=True):
                if r.is_secondary or r.is_supplementary or not r.query_sequence:
                    continue
                s = r.query_sequence
                yield r.query_name, (revcomp(s) if r.is_reverse else s)
        return
    import mappy
    for name, seq, _ in mappy.fastx_read(path):
        yield name, seq


def limited(it, max_reads, every):
    k = 0
    for item in it:
        if k >= max_reads * every:
            return
        if k % every == 0:
            yield item
        k += 1


def contig_lengths(ref):
    import mappy
    return {name: len(seq) for name, seq, _ in mappy.fastx_read(ref)}


def select_windows(kept, ctg_len, n_windows, n_reads, depth, rng, offset=0.0):
    """Cut n_windows evenly spaced windows from the largest contig and thin reads starting in them to depth.
    offset shifts every window centre by that fraction of the spacing (0.5 = halfway between the default centres)."""
    ctg = max(ctg_len, key=ctg_len.get)
    on = sorted((r for r in kept if r["ctg"] == ctg), key=lambda r: r["start"])
    if not on:
        sys.exit("no uniquely mapped read on the largest contig %s" % ctg)
    lmean = sum(r["end"] - r["start"] for r in on) / len(on)
    glen = ctg_len[ctg]
    width = min(int(n_reads * lmean / depth), glen)
    if width * n_windows > glen:
        n_windows = max(1, glen // width)
        print("note: window width %d bp; only %d non-overlapping window(s) fit on %s" % (width, n_windows, ctg))
    out = []
    for w in range(n_windows):
        centre = (w + 0.5 + offset) * glen / n_windows
        g0 = int(min(max(centre - width / 2, 0), glen - width))
        inwin = [r for r in on if g0 <= r["start"] < g0 + width]
        bases = sum(r["end"] - r["start"] for r in inwin)
        local = bases / width if width else 0
        keep_p = min(1.0, depth / local) if local > 0 else 1.0
        sel = [r for r in inwin if rng.random() < keep_p]
        out.append(dict(index=w + 1, ctg=ctg, g0=g0, width=width, available_reads=len(inwin),
                        available_depth=local, keep_prob=keep_p, reads=sel))
    return out


def write_set(outdir, name, reads, theta, extra):
    cmap = {c: i for i, c in enumerate(sorted({r["ctg"] for r in reads}))}
    recs = [dict(name=r["name"], contig=cmap[r["ctg"]], start=r["start"], end=r["end"],
                 strand=r["strand"], seq=r["seq"]) for r in reads]
    pairs = true_pairs(recs, 0.1)
    p = lambda s: os.path.join(outdir, name + s)
    with open(p("_reads.fasta"), "w") as fh:
        for r in recs:
            fh.write(">%s\n%s\n" % (r["name"], r["seq"]))
    with open(p("_fwd_reads.fasta"), "w") as fh:
        for r in recs:
            fh.write(">%s\n%s\n" % (r["name"], revcomp(r["seq"]) if r["strand"] == "-" else r["seq"]))
    write_truth(p(".txt"), recs, pairs, False)
    write_truth(p("_fwd.txt"), recs, pairs, True)
    with open(p("_reads.tsv"), "w") as fh:
        fh.write("read\tcontig\tstart\tend\tstrand\tlength\n")
        for r in recs:
            fh.write("%s\t%d\t%d\t%d\t%s\t%d\n" % (r["name"], r["contig"], r["start"], r["end"],
                                                   r["strand"], len(r["seq"])))
    true_ = [q for q in pairs if q[3] >= theta]
    n = len(recs)
    opp = sum(1 for q in true_ if not q[4])
    deg = [0] * n
    for q in true_:
        deg[q[0]] += 1
        deg[q[1]] += 1
    summ = dict(set=name, n_reads=n, mean_read_length=(sum(len(r["seq"]) for r in recs) / n) if n else 0,
                mean_span=(sum(r["end"] - r["start"] for r in recs) / n) if n else 0,
                frac_reads_minus_strand=(sum(r["strand"] == "-" for r in recs) / n) if n else 0,
                theta=theta, n_true_pairs=len(true_),
                mean_true_partners_per_read=(2 * len(true_) / n) if n else 0,
                reads_with_no_true_partner=sum(1 for d in deg if d == 0),
                frac_true_pairs_opposite_strand=(opp / len(true_)) if true_ else None)
    summ.update(extra)
    with open(p("_summary.json"), "w") as fh:
        json.dump(summ, fh, indent=1)
    return summ


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reads", required=True, help="FASTA/FASTQ (.gz ok) or unaligned BAM")
    ap.add_argument("--ref", required=True, help="reference FASTA of the same strain")
    ap.add_argument("--read-type", choices=sorted(PRESETS), required=True)
    ap.add_argument("--out-prefix", required=True, help="OUTDIR/PREFIX; sets are named PREFIX_w1, PREFIX_w2, ...")
    ap.add_argument("--n-windows", type=int, default=3)
    ap.add_argument("--n-reads", type=int, default=1000, help="target reads per window (default 1000, like NCTC)")
    ap.add_argument("--depth", type=float, default=10.0,
                    help="coverage inside a window after thinning (about 1.3 x depth true partners per read)")
    ap.add_argument("--max-reads", type=int, default=100000, help="map at most this many reads of the input")
    ap.add_argument("--every", type=int, default=1,
                    help="use every k-th input read (use k>1 for a very large file, so the reads come from the whole file)")
    ap.add_argument("--min-mapq", type=int, default=20)
    ap.add_argument("--min-qcov", type=float, default=0.8)
    ap.add_argument("--min-length", type=int, default=1000)
    ap.add_argument("--threads", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--theta", type=float, default=0.2)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--offset", type=float, default=0.0,
                    help="shift the window centres by this fraction of their spacing (0.5 = between the default windows)")
    ap.add_argument("--exclude-reads", nargs="*", default=[], metavar="TSV",
                    help="NAME_reads.tsv files of earlier sets: their reads are not used (held-out sets)")
    a = ap.parse_args()
    try:
        import mappy  # noqa: F401
    except ImportError:
        sys.exit("needs mappy: pip install mappy")

    outdir = os.path.dirname(os.path.abspath(a.out_prefix))
    os.makedirs(outdir, exist_ok=True)
    stem = os.path.basename(a.out_prefix)
    preset = PRESETS[a.read_type]
    ctg_len = contig_lengths(a.ref)

    def stream():
        return ((n, s) for n, s in limited(read_sequences(a.reads), a.max_reads, a.every) if len(s) >= a.min_length)

    items = stream()
    work = lambda it: classify(it, a.min_mapq, a.min_qcov)
    reasons = {}
    kept = []
    seen = set()
    if a.threads > 1:
        import multiprocessing as mp
        pool = mp.Pool(a.threads, initializer=_init_worker, initargs=(a.ref, preset))
        res = pool.imap(_classify_default(a), items, chunksize=64)
    else:
        _init_worker(a.ref, preset)
        pool = None
        res = map(work, items)
    total = 0
    for name, hit, why in res:
        total += 1
        reasons[why] = reasons.get(why, 0) + 1
        if total % 10000 == 0:
            print("mapped %d reads, kept %d" % (total, len(kept)), flush=True)
        if hit is None:
            continue
        nm = name.split()[0]
        if nm in seen:
            nm = "%s_%d" % (nm, total)
        seen.add(nm)
        kept.append(dict(ord=total, name=nm, ctg=hit["contig"], start=hit["start"], end=hit["end"],
                         strand=hit["strand"]))
    if pool:
        pool.close()
    print("reads mapped: %d; unique and usable: %d; %s" % (total, len(kept), reasons))
    if not kept:
        sys.exit("no usable reads: check that --ref is the right strain and --read-type matches the data")

    excluded = 0
    if a.exclude_reads:
        drop = set()
        for tsv in a.exclude_reads:
            with open(tsv) as fh:
                next(fh)
                drop.update(line.split("\t", 1)[0] for line in fh if line.strip())
        before = len(kept)
        kept = [r for r in kept if r["name"] not in drop]
        excluded = before - len(kept)
        print("excluded %d reads used by %d earlier set(s)" % (excluded, len(a.exclude_reads)))
    rng = random.Random(a.seed)
    wins = select_windows(kept, ctg_len, a.n_windows, a.n_reads, a.depth, rng, a.offset)
    # only the reads that were selected are read a second time (positions, not sequences, were kept above)
    need = {r["ord"] for w in wins for r in w["reads"]}
    seqs = {}
    for idx, (_, sq) in enumerate(stream(), 1):
        if idx in need:
            seqs[idx] = sq
            if len(seqs) == len(need):
                break
    for w in wins:
        for r in w["reads"]:
            r["seq"] = seqs[r["ord"]]
    summaries = []
    for w in wins:
        name = "%s_w%d" % (stem, w["index"])
        extra = dict(reads_file=os.path.basename(a.reads), reference=os.path.basename(a.ref), read_type=a.read_type,
                     preset=preset, contig=w["ctg"], window_start=w["g0"], window_width=w["width"],
                     available_reads_in_window=w["available_reads"], available_depth=round(w["available_depth"], 2),
                     keep_probability=round(w["keep_prob"], 4), target_depth=a.depth, seed=a.seed,
                     min_mapq=a.min_mapq, min_qcov=a.min_qcov, input_reads_mapped=total, drop_reasons=reasons,
                     window_offset=a.offset, excluded_reads=excluded,
                     exclude_files=[os.path.basename(t) for t in a.exclude_reads])
        s = write_set(outdir, name, w["reads"], a.theta, extra)
        summaries.append(s)
        print("%s: %d reads, mean length %.0f, %d true pairs (theta >= %.2f), %.2f partners per read, "
              "%d reads without partner" % (name, s["n_reads"], s["mean_read_length"], s["n_true_pairs"], a.theta,
                                            s["mean_true_partners_per_read"], s["reads_with_no_true_partner"]))
    if any(s["n_reads"] < 0.5 * a.n_reads for s in summaries):
        print("warning: a window holds fewer than half of --n-reads; raise --max-reads or lower --depth")


def _classify_default(a):
    return _Classifier(a.min_mapq, a.min_qcov)


class _Classifier:
    """Picklable callable for multiprocessing (a lambda would not pickle with the spawn start method)."""

    def __init__(self, min_mapq, min_qcov):
        self.min_mapq, self.min_qcov = min_mapq, min_qcov

    def __call__(self, item):
        return classify(item, self.min_mapq, self.min_qcov)


if __name__ == "__main__":
    main()
