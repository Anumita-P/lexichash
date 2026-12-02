#!/bin/bash
# Submit one job per NCTC data set (the 41 of the Spectral Jaccard Similarity repository, or a chosen subset).
#   hpc/submit_nctc.sh [--only "NCTC1080 NCTC129"] [--limit N] [--evals "scorer mask multiscale minhash"]
#                      [--seeds "1 2 3"] [--alphas "5"] [--n-hash 500] [--cpus 8] [--walltime HH:MM:SS] [--force]
# Data sets whose result files already exist are skipped (restart-safe), unless --force.
# DRY_RUN=1 shows what would be submitted.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/site.env"; source "$HERE/lib.sh"
ONLY=""; LIMIT=0; EVALS="scorer"; SEEDS="1 2 3"; ALPHAS="5"; N_HASH=500; CPUS="$CPUS_NCTC"; WALL="$WALL_NCTC"; FORCE=0
while [ $# -gt 0 ]; do
  case "$1" in
    --only) ONLY="$2"; shift 2 ;;
    --limit) LIMIT="$2"; shift 2 ;;
    --evals) EVALS="$2"; shift 2 ;;
    --seeds) SEEDS="$2"; shift 2 ;;
    --alphas) ALPHAS="$2"; shift 2 ;;
    --n-hash) N_HASH="$2"; shift 2 ;;
    --cpus) CPUS="$2"; shift 2 ;;
    --walltime) WALL="$2"; shift 2 ;;
    --force) FORCE=1; shift ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
if [ -n "$ONLY" ]; then NAMES="$ONLY"; else
  NAMES="$(ls "$SJS_DIR/filtered_fasta/" | sed -n 's/_reads\.fasta$//p' | sort)"
fi
[ -n "$NAMES" ] || { echo "no data sets found in $SJS_DIR/filtered_fasta (run hpc/setup_env.sh)" >&2; exit 1; }
# Aqua allows only a limited number of jobs per user (qsub: "would exceed per-user limit on resource smallq in complex", seen after 20).
# When that happens we stop without an error; run the same command again later: finished data sets are skipped and data sets whose
# job is still queued or running (job id kept in $LOG_DIR/nctc_jobs/<name>.id) are not submitted twice.
mkdir -p "$LOG_DIR/nctc_jobs"
job_alive() { local id; id="$(cat "$LOG_DIR/nctc_jobs/$1.id" 2>/dev/null || true)"; [ -n "$id" ] && command -v "${QSTAT:-qstat}" >/dev/null 2>&1 && "${QSTAT:-qstat}" "$id" >/dev/null 2>&1; }
n=0; skipped=0; running=0; hit_limit=0
for name in $NAMES; do
  if [ "$FORCE" != 1 ]; then
    all_done=1
    for ev in $EVALS; do nctc_eval_done "$ev" "$name" || all_done=0; done
    if [ "$all_done" = 1 ]; then skipped=$((skipped+1)); continue; fi
  fi
  [ "$LIMIT" -gt 0 ] && [ "$n" -ge "$LIMIT" ] && break
  if job_alive "$name"; then running=$((running+1)); continue; fi
  if ! out="$("$HERE/submit.sh" job_nctc.sh "nctc_$name" "$CPUS" "$WALL" --mem "$MEM_NCTC" \
        DATASET="$name" EVALS="$EVALS" SEEDS="$SEEDS" ALPHAS="$ALPHAS" N_HASH="$N_HASH" FORCE="$FORCE" 2>&1)"; then
    echo "$out" >&2
    if echo "$out" | grep -qi "per-user limit"; then hit_limit=1; break; fi
    exit 1
  fi
  echo "$out" | tail -1 > "$LOG_DIR/nctc_jobs/$name.id"
  n=$((n+1))
done
echo "submitted $n job(s), skipped $skipped data set(s) with existing results, $running already queued or running" >&2
[ "$hit_limit" = 1 ] && echo "queue limit reached: run this same command again when some jobs have finished (nothing is submitted twice)" >&2
echo "watch with: qstat -an   (cancel one with qdel JOBID)" >&2
