#!/bin/bash
# One job per real-read set (made by evaluation/prepare_long_reads.py) in a folder.
#   hpc/submit_real.sh --sets-dir DIR [--only "PREFIX ..."] [--seeds "1 2 3"] [--alphas "5 10 20"] [--n-hash 500]
#                      [--cpus 8] [--walltime HH:MM:SS] [--out-dir real_reads] [--force]
# A set is NAME when DIR holds NAME_reads.fasta and NAME.txt (plus the _fwd copies). Finished sets are skipped;
# DRY_RUN=1 shows what would be submitted.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/site.env"; source "$HERE/lib.sh"
SDIR=""; ONLY=""; SEEDS="1 2 3"; ALPHAS="5 10 20"; N_HASH=500; CPUS="$CPUS_NCTC"; WALL="$WALL_SIM"; OUTD=real_reads; FORCE=0
while [ $# -gt 0 ]; do
  case "$1" in
    --sets-dir) SDIR="$2"; shift 2 ;;
    --only) ONLY="$2"; shift 2 ;;
    --seeds) SEEDS="$2"; shift 2 ;;
    --alphas) ALPHAS="$2"; shift 2 ;;
    --n-hash) N_HASH="$2"; shift 2 ;;
    --cpus) CPUS="$2"; shift 2 ;;
    --walltime) WALL="$2"; shift 2 ;;
    --out-dir) OUTD="$2"; shift 2 ;;
    --force) FORCE=1; shift ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
[ -n "$SDIR" ] && [ -d "$SDIR" ] || { echo "--sets-dir DIR is needed (a folder made by prepare_long_reads.py)" >&2; exit 2; }
SDIR="$(cd "$SDIR" && pwd)"
shopt -s nullglob
n=0; skipped=0
for f in "$SDIR"/*_reads.fasta; do
  name="$(basename "$f" _reads.fasta)"
  case "$name" in *_fwd) continue ;; esac
  [ -s "$SDIR/$name.txt" ] || continue
  if [ -n "$ONLY" ]; then ok=0; for p in $ONLY; do case "$name" in "$p"*) ok=1 ;; esac; done; [ $ok = 1 ] || continue; fi
  if [ "$FORCE" != 1 ] && [ -s "$RESULTS_DIR/$OUTD/${name}_mixed_summary.csv" ] && [ -s "$RESULTS_DIR/$OUTD/${name}_fwd_summary.csv" ]; then
    skipped=$((skipped+1)); continue
  fi
  "$HERE/submit.sh" job_real.sh "rl_${name#ecoli_}" "$CPUS" "$WALL" --mem "$MEM_NCTC" \
    SETS_DIR="$SDIR" NAME="$name" SEEDS="$SEEDS" ALPHAS="$ALPHAS" N_HASH="$N_HASH" REAL_OUT="$OUTD" FORCE="$FORCE"
  n=$((n+1))
done
echo "submitted $n job(s), skipped $skipped set(s) with existing results" >&2
