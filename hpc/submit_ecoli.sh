#!/bin/bash
# E. coli runtime benchmark: one prepare job, then one job per (method, size), started when prepare has finished.
#   hpc/submit_ecoli.sh [--methods "cpp py_lexichash py_minhash"] [--sizes "10000 30000 50000 70000 90000 113378 126923"]
#                       [--skip-prepare] [--shared]
# Default methods: cpp py_lexichash. cpp_tN and py_lexichash_tN (N = 2, 4, 8, ...) run the C++ program / the Python package with N threads or processes (scaling of the wall time). Add py_minhash for the paper's baseline (very slow: quadratic in the number of reads).
# --shared asks for a single core instead of the whole node (shorter queue, less reliable timings).
# A (method, size) that already has a result file is not submitted again.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/site.env"
METHODS="cpp py_lexichash"; SIZES="10000 30000 50000 70000 90000 113378 126923"; PREP=1; SHARED=0
while [ $# -gt 0 ]; do
  case "$1" in
    --methods) METHODS="$2"; shift 2 ;;
    --sizes) SIZES="$2"; shift 2 ;;
    --skip-prepare) PREP=0; shift ;;
    --shared) SHARED=1; shift ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
DEP=()
mkdir -p "$LOG_DIR/ecoli_jobs"
job_alive() { local id; id="$(cat "$LOG_DIR/ecoli_jobs/$1.id" 2>/dev/null || true)"; [ -n "$id" ] && command -v "${QSTAT:-qstat}" >/dev/null 2>&1 && "${QSTAT:-qstat}" "$id" >/dev/null 2>&1; }
if [ "$PREP" = 1 ] && [ ! -s "$ECOLI_DIR/filtered.fasta" ]; then
  if job_alive prepare; then               # a prepare job from an earlier call is still queued or running: wait for that one
    PID="$(cat "$LOG_DIR/ecoli_jobs/prepare.id")"; echo "prepare job already queued or running: $PID" >&2
  else
    PID="$("$HERE/submit.sh" job_ecoli_prepare.sh ec_prepare 1 "$WALL_PREP" --mem 16gb | tail -1)"
    echo "$PID" > "$LOG_DIR/ecoli_jobs/prepare.id"; echo "prepare job: $PID" >&2
  fi
  DEP=(--depend "$PID")
fi
# Aqua limits the number of jobs (and probably cores) per user: when qsub refuses, stop without an error. Run the same command again
# later: finished runs are skipped and runs whose job is still queued or running (job id in $LOG_DIR/ecoli_jobs/) are not submitted twice.
n=0; running=0; hit_limit=0
for method in $METHODS; do
  case "$method" in
    cpp) short=cpp; wall="$WALL_ECOLI_CPP"; mem=16gb ;;
    py_lexichash) short=pylh; wall="$WALL_ECOLI_PYLH"; mem=24gb ;;
    py_minhash) short=pymh; wall="$WALL_ECOLI_PYMH"; mem=64gb ;;
    py_lexichash_t[0-9]*) short="pylht${method#py_lexichash_t}"; wall="$WALL_ECOLI_PYLH"; mem=24gb ;;   # Python with N processes
    cpp_t[0-9]*) short="cppt${method#cpp_t}"; wall="$WALL_ECOLI_CPP"; mem=16gb ;;   # C++ with N threads: whole node, wall-time scaling
    *) echo "unknown method $method" >&2; exit 2 ;;
  esac
  for size in $SIZES; do
    if [ -s "$ECOLI_DIR/results/${method}_${size}.csv" ] && grep -q ',ok' "$ECOLI_DIR/results/${method}_${size}.csv"; then
      echo "skip $method $size (done)" >&2; continue
    fi
    if job_alive "${method}_${size}"; then running=$((running+1)); echo "skip $method $size (job still queued or running)" >&2; continue; fi
    # a whole node is requested anyway: ask for almost all of its memory (about 190 GB), so that a large size cannot be killed by a limit
    if [ "$SHARED" = 1 ]; then flags=(--mem "$mem"); else flags=(--mem "${ECOLI_EXCL_MEM:-180gb}" --exclusive); fi
    if ! out="$("$HERE/submit.sh" job_ecoli_run.sh "ec_${short}_${size}" 1 "$wall" "${flags[@]}" ${DEP[@]+"${DEP[@]}"} \
          METHOD="$method" SIZE="$size" 2>&1)"; then
      echo "$out" >&2
      if echo "$out" | grep -qi "limit"; then hit_limit=1; break 2; fi
      exit 1
    fi
    echo "$out" | tail -1 > "$LOG_DIR/ecoli_jobs/${method}_${size}.id"
    n=$((n+1))
  done
done
echo "submitted $n run job(s), $running already queued or running; when they have finished: hpc/submit.sh job_ecoli_summary.sh ec_summary 1 00:30:00" >&2
if [ "$hit_limit" = 1 ]; then echo "queue limit reached: run this same command again when some jobs have finished; nothing is submitted twice" >&2; fi
