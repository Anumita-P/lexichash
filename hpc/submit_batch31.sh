#!/bin/bash
# Submit the jobs of batch 31 (the seed-paper experiments, evaluation/PLAN_batch31.md).
#   hpc/submit_batch31.sh --task TASK [--only "NAME ..."] [--sims "1 2 3"] [--genome FASTA] [--sets-dir DIR] [--seeds "1 2 3"]
#                         [--modes "raw hpc cap2"] [--cpus 8] [--walltime HH:MM:SS] [--small] [--force]
# TASK:
#   e1             pair-level error curves (one job, about 30 min)
#   e2             error type at fixed total error, full grid, one job per simulation seed (--sims, default "1 2 3"); modes raw only
#   e3sim          homopolymer share q of the indels, full grid, one job per simulation seed; modes raw hpc cap2
#   e3nctc         homopolymer reductions on the NCTC sets, one job per set (--only to choose; default all 41)
#   e3real         homopolymer reductions on real-read sets (--sets-dir made by prepare_long_reads.py; the _fwd copy of each set is used)
#   e4nctc         edit-tolerant match on the NCTC sets, one job per set
#   e4sim          edit-tolerant match on simulated sets (design e4), one job per simulation seed
# --small: tiny grids and 150 reads (a few minutes) to check the whole chain before the real run.
# With --genome FASTA the simulated sets use 1.2 Mb windows of that genome instead of a random genome.
# Finished jobs are skipped (their result files exist); DRY_RUN=1 shows what would be submitted.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/site.env"; source "$HERE/lib.sh"
TASK=""; ONLY=""; SIMS="1 2 3"; GENOME=""; SDIR=""; SEEDS="1 2 3"; MODES=""; CPUS="$CPUS_NCTC"; WALL=""; FORCE=0; SMALL=0; NREADS=1000; FULLV=1; NHASH=500
while [ $# -gt 0 ]; do
  case "$1" in
    --task) TASK="$2"; shift 2 ;;
    --only) ONLY="$2"; shift 2 ;;
    --sims) SIMS="$2"; shift 2 ;;
    --genome) GENOME="$2"; shift 2 ;;
    --sets-dir) SDIR="$2"; shift 2 ;;
    --seeds) SEEDS="$2"; shift 2 ;;
    --modes) MODES="$2"; shift 2 ;;
    --cpus) CPUS="$2"; shift 2 ;;
    --walltime) WALL="$2"; shift 2 ;;
    --small) SMALL=1; NREADS=150; FULLV=0; NHASH=50; shift ;;
    --force) FORCE=1; shift ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
[ -n "$TASK" ] || { sed -n '2,20p' "$0" >&2; exit 2; }
B="$RESULTS_DIR/batch31"
n=0; skipped=0
sub() {  # sub NAME WALL VAR=VAL ...
  local name="$1" wall="$2"; shift 2
  "$HERE/submit.sh" job_batch31.sh "$name" "$CPUS" "${WALL:-$wall}" --mem "$MEM_NCTC" "$@" SEEDS="$SEEDS" FORCE="$FORCE" SMALL="$SMALL" NREADS="$NREADS" N_HASH="$NHASH"
  n=$((n+1))
}
nctc_names() { if [ -n "$ONLY" ]; then echo "$ONLY"; else ls "$SJS_DIR/filtered_fasta/" | sed -n 's/_reads\.fasta$//p' | sort; fi; }
case "$TASK" in
  e1)
    if [ "$FORCE" != 1 ] && [ -s "$B/e1/pair_curves_summary.md" ]; then skipped=1; else sub b31_e1 02:00:00 TASK=e1; fi ;;
  e2|e3sim)
    design=e2; [ "$TASK" = e3sim ] && design=e3
    m="${MODES:-raw}"; [ "$TASK" = e3sim ] && m="${MODES:-raw hpc cap2}"
    for s in $SIMS; do
      sub "b31_${design}_r$s" 12:00:00 TASK=grid DESIGN="$design" SIMS="$s" MODES="$m" GENOME="$GENOME" FULL="$FULLV"
    done ;;
  e3nctc)
    for name in $(nctc_names); do
      if [ "$FORCE" != 1 ] && [ -s "$B/nctc/${name}__raw_summary.csv" ] && [ -s "$B/nctc/${name}__hpc_summary.csv" ] && [ -s "$B/nctc/${name}__cap2_summary.csv" ]; then skipped=$((skipped+1)); continue; fi
      sub "b31_n_$name" 04:00:00 TASK=nctc DATASET="$name" MODES="${MODES:-raw hpc cap2}"
    done ;;
  e3real)
    [ -n "$SDIR" ] && [ -d "$SDIR" ] || { echo "--sets-dir DIR is needed (a folder made by prepare_long_reads.py)" >&2; exit 2; }
    SDIR="$(cd "$SDIR" && pwd)"
    shopt -s nullglob
    for f in "$SDIR"/*_reads.fasta; do
      name="$(basename "$f" _reads.fasta)"; case "$name" in *_fwd) continue ;; esac
      [ -s "$SDIR/${name}_fwd.txt" ] || continue
      if [ -n "$ONLY" ]; then ok=0; for p in $ONLY; do case "$name" in "$p"*) ok=1 ;; esac; done; [ $ok = 1 ] || continue; fi
      if [ "$FORCE" != 1 ] && [ -s "$B/real/${name}__raw_summary.csv" ] && [ -s "$B/real/${name}__hpc_summary.csv" ] && [ -s "$B/real/${name}__cap2_summary.csv" ]; then skipped=$((skipped+1)); continue; fi
      grp=real; case "$name" in *ont*) grp=ont ;; *hifi*|*ccs*) grp=hifi ;; *pfal*|*falc*) grp=pfal ;; esac
      sub "b31_r_${name#ecoli_}" 06:00:00 TASK=real SETS_DIR="$SDIR" NAME="$name" GROUP="$grp" MODES="${MODES:-raw hpc cap2}"
    done ;;
  e4nctc)
    for name in $(nctc_names); do
      if [ "$FORCE" != 1 ] && [ -s "$B/tolerant/${name}_summary.csv" ]; then skipped=$((skipped+1)); continue; fi
      sub "b31_t_$name" 04:00:00 TASK=tolerant_nctc DATASET="$name"
    done ;;
  e4sim)
    for s in $SIMS; do sub "b31_t4_r$s" 08:00:00 TASK=tolerant_grid DESIGN=e4 SIMS="$s" GENOME="$GENOME" FULL="$FULLV"; done ;;
  *) echo "unknown task: $TASK" >&2; exit 2 ;;
esac
echo "submitted $n job(s), skipped $skipped" >&2
