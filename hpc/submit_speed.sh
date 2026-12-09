#!/bin/bash
# Batch 40: submit the sketch-speed timings (hpc/job_speed.sh) on whole Aqua nodes. Kept apart from the other Aqua work:
# its own code folder (this checkout, ~/lexichash_speed), results (~/lh_speed_results), logs (~/lh_speed_logs) and tools
# (~/lh_speed_tools). Nothing in ~/lexichash, ~/lh_results or ~/lh_logs is read or written, except the FASTA in ~/sjs (read only).
#   bash hpc/submit_speed.sh [--parts "short full1 full2 full3"] [--reps 3] [--sets N]
# DRY_RUN=1 prints the qsub commands and submits nothing. A part that has finished (done_<part> in the results folder) or whose job
# is still queued or running is not submitted again.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
export LOG_DIR="${SPEED_LOG_DIR:-$HOME/lh_speed_logs}"
SPEED_OUT="${SPEED_OUT:-$HOME/lh_speed_results}"; TOOLS_DIR="${TOOLS_DIR:-$HOME/lh_speed_tools}"
PARTS="short full1 full2 full3"; REPS=3; SETS=""
while [ $# -gt 0 ]; do
  case "$1" in
    --parts) PARTS="$2"; shift 2 ;;
    --reps) REPS="$2"; shift 2 ;;
    --sets) SETS="$2"; shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
source "$HERE/site.env"
n_fa=$(ls "$SJS_DIR"/filtered_fasta/*_reads.fasta 2>/dev/null | wc -l)
[ "$n_fa" -gt 0 ] || { echo "no FASTA in $SJS_DIR/filtered_fasta" >&2; exit 1; }
for b in "$TOOLS_DIR/mash-Linux64-v2.3/mash" "$TOOLS_DIR/minimap2-2.31_x64-linux/minimap2"; do
  [ -x "$b" ] || { echo "missing $b: run hpc/setup_speed_tools.sh first" >&2; exit 1; }
done
mkdir -p "$LOG_DIR/speed_jobs" "$SPEED_OUT"
job_alive() { local id; id="$(cat "$LOG_DIR/speed_jobs/$1.id" 2>/dev/null || true)"; [ -n "$id" ] && command -v "${QSTAT:-qstat}" >/dev/null 2>&1 && "${QSTAT:-qstat}" "$id" >/dev/null 2>&1; }
n=0
for part in $PARTS; do
  if [ -e "$SPEED_OUT/done_$part" ]; then echo "skip $part (done)" >&2; continue; fi
  if job_alive "$part"; then echo "skip $part (job still queued or running)" >&2; continue; fi
  case "$part" in short) wall="${WALL_SPEED_SHORT:-06:00:00}" ;; *) wall="${WALL_SPEED_FULL:-12:00:00}" ;; esac
  out="$("$HERE/submit.sh" job_speed.sh "speed_$part" 1 "$wall" --exclusive --mem "${SPEED_MEM:-180gb}" \
        PART="$part" SPEED_OUT="$SPEED_OUT" TOOLS_DIR="$TOOLS_DIR" REPS="$REPS" SPEED_SETS="$SETS" LOG_DIR="$LOG_DIR")"
  echo "$out" | tail -1 > "$LOG_DIR/speed_jobs/$part.id"
  n=$((n+1))
done
echo "submitted $n job(s) (${DRY_RUN:+dry run, }whole nodes, one thread per program). Watch: qstat -an; results in $SPEED_OUT" >&2
