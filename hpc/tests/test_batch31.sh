#!/bin/bash
# Local test (fake qsub) of hpc/submit_batch31.sh + job_batch31.sh on tiny settings (--small: 150 reads, 50 masks, seed 1).
#   LH_PREBUILT=<compiled lexichash> bash hpc/tests/test_batch31.sh
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
T="${TEST_DIR:-/tmp/hpc_test_b31}"; rm -rf "$T"; mkdir -p "$T"
export RESULTS_DIR="$T/results" LOG_DIR="$T/logs" SCRATCH_BASE="$T/scratch" VENV="$T/none" CPUS_NCTC=2 MODULES=" " SJS_DIR="$T/sjs"
export QSUB="$ROOT/hpc/tests/fake_qsub.sh"
fail() { echo "FAIL: $*"; exit 1; }
ok() { echo "ok: $*"; }
: "${LH_PREBUILT:?}"
S="bash $ROOT/hpc/submit_batch31.sh"
# --- submit logic (nothing runs)
msg="$(DRY_RUN=1 $S --task e2 2>&1)"; echo "$msg" | grep -q "submitted 3 job(s)" || fail "e2 default sims: $msg"; ok "e2: one job per simulation seed"
msg="$(DRY_RUN=1 $S --task e3sim --sims "1 2" 2>&1)"; echo "$msg" | grep -q "submitted 2 job(s)" || fail "e3sim --sims: $msg"; ok "e3sim --sims"
msg="$(DRY_RUN=1 $S --task e3nctc --only "NCTC1 NCTC2" 2>&1)"; echo "$msg" | grep -q "submitted 2 job(s)" || fail "e3nctc --only: $msg"; ok "e3nctc --only"
msg="$(DRY_RUN=1 $S --task e4nctc --only "NCTC1" 2>&1)"; echo "$msg" | grep -q "submitted 1 job(s)" || fail "e4nctc: $msg"; ok "e4nctc"
msg="$($S --task nonsense 2>&1)" && fail "unknown task accepted"; ok "unknown task refused"
msg="$($S --task e3real 2>&1)" && fail "e3real without --sets-dir accepted"; ok "e3real needs --sets-dir"
# --- end to end, tiny
$S --task e1 --small --seeds "1" >/dev/null 2>&1
[ -s "$RESULTS_DIR/batch31/e1/pair_curves_summary.md" ] || fail "e1 summary: $(tail -5 "$LOG_DIR"/b31_e1.err)"; ok "e1: tiny run wrote curves, detection table and summary"
msg="$($S --task e1 --small --seeds "1" 2>&1)"; echo "$msg" | grep -q "skipped 1" || fail "e1 restart: $msg"; ok "e1: finished result is skipped"
$S --task e2 --small --sims "1" --seeds "1" >/dev/null 2>&1
n=$(ls "$RESULTS_DIR"/batch31/e2/*__raw_summary.csv 2>/dev/null | wc -l); [ "$n" = 9 ] || fail "e2 expected 9 raw summaries, got $n: $(tail -5 "$LOG_DIR"/b31_e2_r1.err)"; ok "e2: 9 data sets scored (3 error rates x 3 substitution shares)"
$S --task e3sim --small --sims "1" --seeds "1" >/dev/null 2>&1
for m in raw hpc cap2; do [ -s "$RESULTS_DIR/batch31/e3/e10_s020_q050_r1__${m}_summary.csv" ] || fail "e3sim $m: $(tail -5 "$LOG_DIR"/b31_e3_r1.err)"; done; ok "e3sim: raw, hpc and cap2 scored for each q"
python3 "$ROOT/evaluation/reduction_study.py" summary --out-dir "$RESULTS_DIR/batch31/e3" >/dev/null || fail "reduction summary"
[ -s "$RESULTS_DIR/batch31/e3/reductions_summary.md" ] || fail "no reductions_summary.md"; ok "reduction summary table written"
$S --task e4sim --small --sims "1" --seeds "1" >/dev/null 2>&1
[ -s "$RESULTS_DIR/batch31/tolerant/tol_e15_s020_q000_r1_summary.csv" ] || fail "e4sim: $(tail -5 "$LOG_DIR"/b31_t4_r1.err)"; ok "e4sim: edit-tolerant evaluation ran"
find "$RESULTS_DIR" -name '*.fasta*' | grep -q . && fail "read FASTA left in the results folder"; ok "no read FASTA in the results folder"
echo "ALL PASS"
