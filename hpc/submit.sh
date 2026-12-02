#!/bin/bash
# Submit one job script with the resources of site.env.
#   hpc/submit.sh JOBSCRIPT NAME CPUS WALLTIME [--exclusive] [--mem 16gb] [--depend JOBID] [VAR=VALUE ...]
# The VAR=VALUE pairs reach the job through a small file (no quoting trouble with spaces or commas).
# The job id is printed on the last line of stdout, so callers can use it for --depend.
# DRY_RUN=1 prints the qsub command and submits nothing. QSUB=<command> replaces qsub (used by the tests).
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"; ROOT="$(dirname "$HERE")"
source "$HERE/site.env"
[ $# -ge 4 ] || { sed -n '2,7p' "$0" >&2; exit 2; }
SCRIPT="$1"; NAME="$2"; CPUS="$3"; WALL="$4"; shift 4
EXCL=0; MEM="16gb"; DEP=""; VARS=()
while [ $# -gt 0 ]; do
  case "$1" in
    --exclusive) EXCL=1; shift ;;
    --mem) MEM="$2"; shift 2 ;;
    --depend) DEP="$2"; shift 2 ;;
    *=*) VARS+=("$1"); shift ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
NAME="${NAME:0:15}"                       # PBS job names are short
mkdir -p "$LOG_DIR"
ENVFILE="$LOG_DIR/$NAME.$(date +%s%N).env"
{
  printf 'export LH_ROOT=%q\n' "$ROOT"
  printf 'export CPUS=%q\n' "$CPUS"
  for kv in "${VARS[@]:-}"; do [ -n "$kv" ] && printf 'export %s=%q\n' "${kv%%=*}" "${kv#*=}"; done
} > "$ENVFILE"

PPN="$CPUS"; [ "$EXCL" = 1 ] && PPN="$NODE_CORES"
cmd=("${QSUB:-qsub}" -N "$NAME" -o "$LOG_DIR/$NAME.out" -e "$LOG_DIR/$NAME.err" -v "LH_JOB_ENV=$ENVFILE")
QUEUE="$PBS_QUEUE"
if [ -z "$QUEUE" ] && [ -n "${PBS_QUEUE_MAP:-}" ]; then      # smallest queue that allows PPN cores
  for pair in $PBS_QUEUE_MAP; do
    if [ "$PPN" -le "${pair%%:*}" ]; then QUEUE="${pair#*:}"; break; fi
  done
  case "$PBS_QUEUE_MAP" in *:*) [ -n "$QUEUE" ] || QUEUE="${PBS_QUEUE_MAP##*:}" ;; esac   # more cores than any limit: the last (largest) queue
fi
[ -n "$QUEUE" ] && cmd+=(-q "$QUEUE")
case "$PBS_FLAVOUR" in
  torque) cmd+=(-l "nodes=1:ppn=$PPN") ;;
  pbspro) cmd+=(-l "select=1:ncpus=$PPN:mem=$MEM"); [ "$EXCL" = 1 ] && cmd+=(-l place=excl) ;;
  *) echo "PBS_FLAVOUR must be torque or pbspro" >&2; exit 2 ;;
esac
cmd+=(-l "walltime=$WALL")
[ -n "$DEP" ] && cmd+=(-W "depend=afterok:$DEP")
# shellcheck disable=SC2206
[ -n "$PBS_EXTRA" ] && cmd+=($PBS_EXTRA)
cmd+=("$HERE/$SCRIPT")

if [ "${DRY_RUN:-0}" = 1 ]; then
  echo "DRY RUN: ${cmd[*]}" >&2; echo "dry.$RANDOM"
else
  echo "submitting $NAME: ${cmd[*]}" >&2
  "${cmd[@]}"
fi
