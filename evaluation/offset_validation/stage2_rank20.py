"""Stage 2 input (PLAN_edge_truth_and_retrieval.md): rerun LexicHash with a 20n budget, same masks, seed and settings, into new
folders (the original runs are not touched). Checks per run that every pool key above the pool's cutoff level is present.

  python3 stage2_rank20.py [--only COHORT]
"""
import argparse, os, shutil, subprocess, sys, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import stage1_edges as S  # noqa: E402

BIN = "/home/claude/ov/bin/lexichash"
OUT = "/home/claude/ov/rank20"


def keys(fn):
    return [tuple(l.split()[:4]) for l in open(fn)]


def main(a):
    for label, cohort, _k, _src, fa, d, s in S.runs():
        if a.only and cohort != a.only:
            continue
        od = os.path.join(OUT, label, "s%d" % s)
        if os.path.exists(os.path.join(od, "done")):
            continue
        os.makedirs(od, exist_ok=True)
        shutil.copy(os.path.join(d, "masks.txt"), os.path.join(od, "masks.txt"))
        cmd = [BIN, "--out", od, "--fasta", fa, "--n_hash", "500", "--alpha", "20", "--n_cpu", "2", "--max_k", "32", "--min_k", "14",
               "--seed", str(s), "--mask_file", os.path.join(od, "masks.txt"), "--sketch_impl", "sa"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode:
            raise RuntimeError(label + r.stderr[-300:])
        pool, big = keys(os.path.join(d, "pairwise_results.txt")), keys(os.path.join(od, "pairwise_results.txt"))
        c = min(int(k[2]) for k in pool)
        above = {k for k in pool if int(k[2]) > c}
        ok = above <= set(big) and sum(int(k[2]) > c for k in big) == len(above)
        lv = collections.Counter(int(k[2]) for k in big)
        complete_to = min(lv) + 1  # the lowest level may be cut by the 20n budget
        open(os.path.join(od, "check.txt"), "w").write("cutoff_level %d\nabove_cutoff_identical %s\ncomplete_down_to_level %d\n" % (c, ok, complete_to))
        if not ok:
            raise RuntimeError(label + " s%d: keys above the cutoff differ" % s)
        open(os.path.join(od, "done"), "w").close()
        print(label, s, "cutoff", c, "complete to", complete_to, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--only"); main(ap.parse_args())
