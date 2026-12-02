#!/bin/bash
# Stand-in for qsub in the local tests: runs the job script immediately and synchronously.
# Understands the flags hpc/submit.sh uses: -N -o -e -q -l -W -v VAR=VALUE; the last argument is the script.
name=job; out=/dev/null; err=/dev/null; vars=()
while [ $# -gt 1 ]; do
  case "$1" in
    -N) name="$2"; shift 2 ;;
    -o) out="$2"; shift 2 ;;
    -e) err="$2"; shift 2 ;;
    -v) vars+=("$2"); shift 2 ;;
    -q|-l|-W|-A) shift 2 ;;
    *) shift ;;
  esac
done
script="$1"
id="$RANDOM$RANDOM.fake"
echo "[fake_qsub] running $name ($script) as job $id" >&2
( export PBS_JOBID="$id"; for v in "${vars[@]}"; do export "$v"; done; bash "$script" >"$out" 2>"$err" ) || echo "[fake_qsub] $name FAILED, see $err" >&2
echo "$id"
