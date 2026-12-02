#!/bin/bash
# E. coli runtime benchmark: one prepare job, then one job per (method, size), started when prepare has finished.
#   hpc/submit_ecoli.sh [--methods "cpp py_lexichash py_minhash"] [--sizes "10000 30000 50000 70000 90000 113378 126923"]
#                       [--skip-prepare] [--shared]
# Default methods: cpp py_lexichash. Add py_minhash for the paper's baseline (very slow: quadratic in the number of reads).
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
if [ "$PREP" = 1 ] && [ ! -s "$ECOLI_DIR/filtered.fasta" ]; then
  PID="$("$HERE/submit.sh" job_ecoli_prepare.sh ec_prepare 1 "$WALL_PREP" --mem 16gb | tail -1)"
  echo "prepare job: $PID" >&2
  DEP=(--depend "$PID")
fi
n=0
for method in $METHODS; do
  case "$method" in
    cpp) short=cpp; wall="$WALL_ECOLI_CPP"; mem=16gb ;;
    py_lexichash) short=pylh; wall="$WALL_ECOLI_PYLH"; mem=24gb ;;
    py_minhash) short=pymh; wall="$WALL_ECOLI_PYMH"; mem=64gb ;;
    *) echo "unknown method $method" >&2; exit 2 ;;
  esac
  for size in $SIZES; do
    if [ -s "$ECOLI_DIR/results/${method}_${size}.csv" ] && grep -q ',ok' "$ECOLI_DIR/results/${method}_${size}.csv"; then
      echo "skip $method $size (done)" >&2; continue
    fi
    flags=(--mem "$mem"); [ "$SHARED" = 1 ] || flags+=(--exclusive)
    "$HERE/submit.sh" job_ecoli_run.sh "ec_${short}_${size}" 1 "$wall" "${flags[@]}" ${DEP[@]+"${DEP[@]}"} \
        METHOD="$method" SIZE="$size" >/dev/null
    n=$((n+1))
  done
done
echo "submitted $n run job(s); when they have finished: hpc/submit.sh job_ecoli_summary.sh ec_summary 1 00:30:00" >&2
