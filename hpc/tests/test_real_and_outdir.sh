#!/bin/bash
# Local test (fake qsub) of hpc/submit_real.sh + job_real.sh and of the --out-dir option of hpc/submit_simulate.sh.
#   LH_PREBUILT=<compiled lexichash> REAL_SET_DIR=<folder made by prepare_long_reads.py> REAL_SET=<NAME> bash hpc/tests/test_real_and_outdir.sh
# The real set is cut to its first 150 reads (truth filtered to match) and scored with 30 masks, seed 1, alphas 5 and 10.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
T="${TEST_DIR:-/tmp/hpc_test_real}"; rm -rf "$T"; mkdir -p "$T/sets"
export RESULTS_DIR="$T/results" LOG_DIR="$T/logs" SCRATCH_BASE="$T/scratch" VENV="$T/none" CPUS_NCTC=2 MODULES=" "   # a blank, not empty: site.env replaces an empty value with the Aqua modules
export QSUB="$ROOT/hpc/tests/fake_qsub.sh"
fail() { echo "FAIL: $*"; exit 1; }
ok() { echo "ok: $*"; }
: "${REAL_SET_DIR:?}"; : "${REAL_SET:?}"
python3 - "$REAL_SET_DIR" "$REAL_SET" "$T/sets" <<'PY'
import sys, json, shutil
src, name, dst = sys.argv[1:]
N = 150
for suf, tsuf in (("_reads.fasta", ".txt"), ("_fwd_reads.fasta", "_fwd.txt")):
    recs, cur = [], None
    for line in open("%s/%s%s" % (src, name, suf)):
        if line.startswith(">"):
            if len(recs) == N: break
            recs.append([line, ""])
        else:
            recs[-1][1] += line
    open("%s/tiny%s" % (dst, suf), "w").write("".join(h + s for h, s in recs))
    with open("%s/tiny%s" % (dst, tsuf), "w") as fo:
        for l in open("%s/%s%s" % (src, name, tsuf)):
            p = l.split()
            if int(p[0]) < N and int(p[1]) < N: fo.write(l)
shutil.copy("%s/%s_summary.json" % (src, name), "%s/tiny_summary.json" % dst)
shutil.copy("%s/%s_reads.tsv" % (src, name), "%s/tiny_reads.tsv" % dst)
PY
bash "$ROOT/hpc/submit_real.sh" --sets-dir "$T/sets" --seeds "1" --alphas "5 10" --n-hash 30
for v in mixed fwd; do [ -s "$RESULTS_DIR/real_reads/tiny_${v}_summary.csv" ] || fail "real-read result ($v): $(tail -5 "$LOG_DIR"/real_tiny.err 2>/dev/null)"; done
grep -q "pipeline_a10" "$RESULTS_DIR/real_reads/tiny_mixed_summary.csv" || fail "alpha 10 pool missing"
[ -s "$RESULTS_DIR/real_reads/tiny_truth_summary.json" ] && [ -s "$RESULTS_DIR/real_reads/tiny_reads.tsv" ] || fail "truth summary / read table not copied"
ok "real-read job: both copies scored, alpha 5 and 10 pools, side files copied"
msg="$(bash "$ROOT/hpc/submit_real.sh" --sets-dir "$T/sets" --seeds "1" --alphas "5 10" --n-hash 30 2>&1)"
echo "$msg" | grep -q "submitted 0 job(s), skipped 1" || fail "restart: $msg"; ok "finished real-read sets are skipped"
msg="$(bash "$ROOT/hpc/submit_real.sh" --sets-dir "$T/sets" --only "other" 2>&1)"
echo "$msg" | grep -q "submitted 0 job(s), skipped 0" || fail "--only filter: $msg"; ok "--only filter"
msg="$(bash "$ROOT/hpc/submit_real.sh" 2>&1)" && fail "missing --sets-dir accepted"; ok "missing --sets-dir refused"
# --out-dir of submit_simulate.sh: the job variables carry SIM_OUT, and the skip check looks in that folder
export SIM_GENOME_DIR="$T/genomes" PBSIM=/bin/true; mkdir -p "$SIM_GENOME_DIR"; printf '>c\nACGT\n' > "$SIM_GENOME_DIR/g.fa"
DRY_RUN=1 bash "$ROOT/hpc/submit_simulate.sh" --sim-seeds "1" --out-dir sim_rc_depth1 --depth 1 >/dev/null 2>&1 || true
f="$(ls -t "$LOG_DIR"/sim_g_1.*.env | head -1)"
grep -q "SIM_OUT=sim_rc_depth1" "$f" && grep -q "DEPTH=1" "$f" || fail "SIM_OUT not passed: $(cat "$f")"
mkdir -p "$RESULTS_DIR/sim_rc_depth1"; touch "$RESULTS_DIR/sim_rc_depth1/g_s1_mixed_summary.csv"; echo x > "$RESULTS_DIR/sim_rc_depth1/g_s1_mixed_summary.csv"
cp "$RESULTS_DIR/sim_rc_depth1/g_s1_mixed_summary.csv" "$RESULTS_DIR/sim_rc_depth1/g_s1_fwd_summary.csv"
msg="$(DRY_RUN=1 bash "$ROOT/hpc/submit_simulate.sh" --sim-seeds "1" --out-dir sim_rc_depth1 2>&1)"
echo "$msg" | grep -q "submitted 0 job(s), skipped 1" || fail "out-dir skip: $msg"
msg="$(DRY_RUN=1 bash "$ROOT/hpc/submit_simulate.sh" --sim-seeds "1" 2>&1)"
echo "$msg" | grep -q "submitted 1 job(s), skipped 0" || fail "default folder independent: $msg"
ok "submit_simulate --out-dir: passed to the job, used by the skip check, default folder unaffected"
echo "ALL PASS"
