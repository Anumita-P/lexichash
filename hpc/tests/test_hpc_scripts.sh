#!/bin/bash
# Local test of the cluster scripts with a fake qsub: submit logic (torque and pbspro command lines, dependencies,
# restart-safety) and a small end-to-end run of the NCTC and E. coli jobs on tiny settings.
#   SJS_DIR=<clone of spectral_jaccard_similarity> LH_PREBUILT=<compiled lexichash> bash hpc/tests/test_hpc_scripts.sh
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
T="${TEST_DIR:-/tmp/hpc_test}"; rm -rf "$T"; mkdir -p "$T"
export SJS_DIR="${SJS_DIR:?set SJS_DIR}" RESULTS_DIR="$T/results" ECOLI_DIR="$T/ecoli" LOG_DIR="$T/logs" SCRATCH_BASE="$T/scratch"
export VENV="$T/none" NODE_CORES=2 CPUS_NCTC=2 WALL_ECOLI_PYMH=01:00:00
fail() { echo "FAIL: $*"; exit 1; }
ok() { echo "ok: $*"; }

# 1. command lines
out="$(PBS_FLAVOUR=torque PBS_QUEUE_MAP=" " DRY_RUN=1 bash "$ROOT/hpc/submit.sh" job_cmd.sh myjob 4 02:00:00 --exclusive LH_CMD='echo a,b c' 2>&1)"
echo "$out" | grep -q -- "-l nodes=1:ppn=2 -l walltime=02:00:00" || fail "torque exclusive line: $out"; ok "torque, exclusive node"
out="$(PBS_FLAVOUR=pbspro PBS_QUEUE=workq DRY_RUN=1 bash "$ROOT/hpc/submit.sh" job_cmd.sh myjob 4 02:00:00 --mem 8gb --depend 12.x 2>&1)"
echo "$out" | grep -q -- "-q workq -l select=1:ncpus=4:mem=8gb -l walltime=02:00:00 -W depend=afterok:12.x" || fail "pbspro line: $out"; ok "pbspro, queue, dependency"
f="$(ls -t "$LOG_DIR"/myjob.*.env | head -1)"
(source "$f"; [ "$CPUS" = 4 ] && [ "$LH_ROOT" = "$ROOT" ]) || fail "env file"; ok "variable file"
out="$(NODE_CORES=40 DRY_RUN=1 bash "$ROOT/hpc/submit.sh" job_cmd.sh myjob 8 02:00:00 2>&1)"
echo "$out" | grep -q -- "-q small8 -l select=1:ncpus=8:mem=16gb -l walltime=02:00:00" || fail "auto queue 8 cores: $out"
out="$(NODE_CORES=40 DRY_RUN=1 bash "$ROOT/hpc/submit.sh" job_cmd.sh myjob 1 02:00:00 --exclusive --mem 64gb 2>&1)"
echo "$out" | grep -q -- "-q small40 -l select=1:ncpus=40:mem=64gb -l place=excl -l walltime=02:00:00" || fail "auto queue whole node: $out"
ok "queue chosen by cores (default pbspro on Aqua)"
out="$(DRY_RUN=1 bash "$ROOT/hpc/submit.sh" job_cmd.sh averyveryverylongjobname 1 00:10:00 2>&1)"
echo "$out" | grep -q -- "-N averyveryverylo " || fail "name truncated to 15: $out"; ok "job name limited to 15 characters"
export QSUB="$ROOT/hpc/tests/fake_qsub.sh"

# 2. NCTC: scorer + mask on two data sets, then restart-safety, then summary
bash "$ROOT/hpc/submit_nctc.sh" --only "NCTC1080 NCTC129" --seeds "1" --n-hash 50 --alphas 5 --evals "scorer mask"
for n in NCTC1080 NCTC129; do
  [ -s "$RESULTS_DIR/multi_nctc/runs/$n.csv" ] || fail "scorer result for $n"
  [ -s "$RESULTS_DIR/mask_nctc/$n.csv" ] || fail "mask result for $n"
done; ok "NCTC jobs produced result files"
msg="$(bash "$ROOT/hpc/submit_nctc.sh" --only "NCTC1080 NCTC129" --seeds "1" --n-hash 50 --alphas 5 --evals "scorer mask" 2>&1)"
echo "$msg" | grep -q "submitted 0 job(s), skipped 2" || fail "restart-safety: $msg"; ok "finished data sets are skipped"
bash "$ROOT/hpc/submit.sh" job_nctc_summary.sh nctc_summary 1 00:10:00 ALPHAS=5 >/dev/null
[ -s "$RESULTS_DIR/multi_nctc/multi_dataset_summary.md" ] || fail "summary"; ok "NCTC summary written"
# 2b. MinHash baseline job (one k, one seed, few hash functions) and its summary
MH_KS="14" bash "$ROOT/hpc/submit_nctc.sh" --only "NCTC1080" --seeds "1" --n-hash 50 --evals "minhash"
[ -s "$RESULTS_DIR/minhash_nctc/NCTC1080.csv" ] || fail "minhash result for NCTC1080"; ok "MinHash baseline job produced a result file"
python3 "$ROOT/evaluation/minhash_summary.py" --minhash-dir "$RESULTS_DIR/minhash_nctc" \
  --long-csv "$RESULTS_DIR/multi_nctc/multi_dataset_long.csv" --out "$T/minhash_vs_lexichash" >/dev/null || fail "minhash summary"
[ -s "$T/minhash_vs_lexichash.md" ] || fail "minhash summary file"; ok "MinHash summary written"
# 2c. simulated-read job (needs a compiled PBSIM3: PBSIM=<executable> PBSIM_DATA=<its data folder>; skipped if not given)
if [ -x "${PBSIM:-/nonexistent}" ] && [ -d "${PBSIM_DATA:-/nonexistent}" ]; then
  export SIM_GENOME_DIR="$T/genomes"; mkdir -p "$SIM_GENOME_DIR"
  python3 -c "
import random; random.seed(3); g=''.join(random.choice('ACGT') for _ in range(120000))
open('$SIM_GENOME_DIR/rnd.fa','w').write('>c1\\n'+'\\n'.join(g[i:i+80] for i in range(0,len(g),80))+'\\n')"
  bash "$ROOT/hpc/submit_simulate.sh" --sim-seeds "1" --depth 6 --seeds "1" --n-hash 50
  for v in mixed fwd; do [ -s "$RESULTS_DIR/sim_rc/rnd_s1_${v}_summary.csv" ] || fail "simulate result ($v)"; done
  [ -s "$RESULTS_DIR/sim_rc/rnd_s1_truth_summary.json" ] || fail "simulate truth summary"
  msg="$(bash "$ROOT/hpc/submit_simulate.sh" --sim-seeds "1" --depth 6 --seeds "1" --n-hash 50 2>&1)"
  echo "$msg" | grep -q "submitted 0 job(s), skipped 1" || fail "simulate restart: $msg"
  python3 "$ROOT/evaluation/summarize_sim_rc.py" --sim-dir "$RESULTS_DIR/sim_rc" --out "$T/sim_rc" >/dev/null || fail "sim summary"
  [ -s "$T/sim_rc.md" ] || fail "sim summary file"; ok "simulated-read jobs, restart-safety and summary"
else
  echo "skip: simulated-read job (set PBSIM and PBSIM_DATA to test it)"
fi

# 3. E. coli: prepare (from a synthetic FASTQ) and runs of the three methods
mkdir -p "$ECOLI_DIR"; cp "${SYN_FASTQ:-/tmp/syn.fastq.gz}" "$ECOLI_DIR/SRR11434956_subreads.fastq.gz"
bash "$ROOT/hpc/submit_ecoli.sh" --methods "cpp py_lexichash py_minhash" --sizes "300 600"
for m in cpp py_lexichash py_minhash; do for s in 300 600; do
  grep -q ',ok' "$ECOLI_DIR/results/${m}_${s}.csv" || fail "ecoli $m $s"
done; done; ok "E. coli jobs produced result files (one per method and size)"
bash "$ROOT/hpc/submit_ecoli.sh" --methods "cpp_t2 py_lexichash_t2" --sizes "600" --skip-prepare
grep -q 'py_lexichash_t2,600,.*,ok' "$ECOLI_DIR/results/py_lexichash_t2_600.csv" || fail "ecoli py_lexichash_t2"; ok "Python multi-process run (py_lexichash_t2)"
grep -q 'cpp_t2,600,.*,ok' "$ECOLI_DIR/results/cpp_t2_600.csv" || fail "ecoli cpp_t2"; ok "C++ thread-scaling run (cpp_t2)"
msg="$(bash "$ROOT/hpc/submit_ecoli.sh" --methods "cpp" --sizes "300 600" 2>&1)"
echo "$msg" | grep -q "submitted 0 run job" || fail "ecoli restart: $msg"; ok "finished E. coli runs are skipped"
bash "$ROOT/hpc/submit.sh" job_ecoli_summary.sh ec_summary 1 00:10:00 >/dev/null
[ -s "$ECOLI_DIR/runtime_summary.md" ] || fail "ecoli summary"; ok "E. coli summary written"
grep -q "Thread / process scaling" "$ECOLI_DIR/runtime_summary.md" || fail "thread-scaling table"; ok "thread-scaling table in the summary"

# 4. generic command job and collection
bash "$ROOT/hpc/submit.sh" job_cmd.sh cmdtest 1 00:10:00 LH_CMD='echo "binary: $LH_BIN"; test -x "$LH_BIN"' >/dev/null
grep -q "binary:" "$LOG_DIR/cmdtest.out" || fail "job_cmd"; ok "generic command job"
HOME="$T/home" bash "$ROOT/hpc/collect.sh" >/dev/null 2>&1 || true
ls "$T"/home/lh_results_*.tar.gz >/dev/null 2>&1 || { mkdir -p "$T/home"; HOME="$T/home" bash "$ROOT/hpc/collect.sh" >/dev/null; }
[ "$(tar tzf "$T"/home/lh_results_*.tar.gz | grep -c multi_dataset_summary.md)" -ge 1 ] || fail "collect"; ok "collect archive"
echo "ALL HPC SCRIPT TESTS PASSED"

# 7. per-user queue limit: stop quietly, remember the submitted jobs, never submit twice
cat > "$T/limit_qsub.sh" <<'EOS'
#!/bin/bash
c="$(cat "$LIMIT_COUNT" 2>/dev/null || echo 0)"; c=$((c+1)); echo "$c" > "$LIMIT_COUNT"
if [ "$c" -gt 2 ]; then echo "qsub: would exceed per-user limit on resource smallq in complex" >&2; exit 38; fi
echo "$c.limit"
EOS
cat > "$T/limit_qstat.sh" <<'EOS'
#!/bin/bash
case "$1" in 1.limit|2.limit) exit 0 ;; *) exit 35 ;; esac
EOS
chmod +x "$T/limit_qsub.sh" "$T/limit_qstat.sh"
export LIMIT_COUNT="$T/limit_count" RESULTS_DIR="$T/results_limit"
msg="$(QSUB="$T/limit_qsub.sh" QSTAT="$T/limit_qstat.sh" bash "$ROOT/hpc/submit_nctc.sh" --only "NCTC1080 NCTC129 NCTC9001 NCTC9002" 2>&1)" || fail "limit run exited with an error: $msg"
echo "$msg" | grep -q "submitted 2 job(s)" || fail "limit: $msg"; echo "$msg" | grep -q "queue limit reached" || fail "limit hint: $msg"
msg="$(QSUB="$T/limit_qsub.sh" QSTAT="$T/limit_qstat.sh" bash "$ROOT/hpc/submit_nctc.sh" --only "NCTC1080 NCTC129 NCTC9001 NCTC9002" 2>&1)" || fail "second run exited with an error"
echo "$msg" | grep -q "2 already queued or running" || fail "no double submission: $msg"; ok "queue limit: stops quietly, jobs not submitted twice"

# 8. E. coli: per-user queue limit stops quietly, a queued run is not submitted twice, whole-node memory
export ECOLI_DIR="$T/ecoli_limit" LOG_DIR="$T/logs_limit"; rm -f "$LIMIT_COUNT"
msg="$(QSUB="$T/limit_qsub.sh" QSTAT="$T/limit_qstat.sh" bash "$ROOT/hpc/submit_ecoli.sh" --skip-prepare --methods "cpp" --sizes "1000 2000 3000 4000" 2>&1)" || fail "ecoli limit run exited with an error: $msg"
echo "$msg" | grep -q "submitted 2 run job(s)" || fail "ecoli limit: $msg"; echo "$msg" | grep -q "queue limit reached" || fail "ecoli limit hint: $msg"
msg="$(QSUB="$T/limit_qsub.sh" QSTAT="$T/limit_qstat.sh" bash "$ROOT/hpc/submit_ecoli.sh" --skip-prepare --methods "cpp" --sizes "1000 2000 3000 4000" 2>&1)" || fail "ecoli second run exited with an error"
echo "$msg" | grep -q "2 already queued or running" || fail "ecoli no double submission: $msg"
printf '#!/bin/bash\necho "$@" > "%s/rec_args.txt"\necho 999.rec\n' "$T" > "$T/rec_qsub.sh"; chmod +x "$T/rec_qsub.sh"
rm -rf "$T/logs_rec"; LOG_DIR="$T/logs_rec" QSUB="$T/rec_qsub.sh" NODE_CORES=40 bash "$ROOT/hpc/submit_ecoli.sh" --skip-prepare --methods "py_lexichash" --sizes "126923" >/dev/null 2>&1
grep -q "select=1:ncpus=40:mem=180gb -l place=excl" "$T/rec_args.txt" || fail "whole-node memory: $(cat "$T/rec_args.txt")"; ok "E. coli: queue limit, no double submission, whole-node memory"
