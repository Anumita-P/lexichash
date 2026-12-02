#!/bin/bash
# Sourced at the top of every job script, AFTER the job's variable file:
#     source "${LH_JOB_ENV:?}"; source "$LH_ROOT/hpc/common.sh"
# (PBS runs a copy of the job script from a spool folder, so the repository path must come from the variable file.)
set -euo pipefail
source "$LH_ROOT/hpc/site.env"
source "$LH_ROOT/hpc/lib.sh"

# Module systems often use unset variables; relax -u while loading.
set +u
if [ -n "${MODULES:-}" ]; then
  type module >/dev/null 2>&1 || source /etc/profile.d/modules.sh 2>/dev/null || true
  for m in $MODULES; do module load "$m"; done
fi
if [ -f "$VENV/bin/activate" ]; then source "$VENV/bin/activate"; fi
set -u

JOBTAG="${PBS_JOBID:-local$$}"; JOBTAG="${JOBTAG%%.*}"
if [ "${USE_LSCRATCH:-0}" = 1 ]; then WORK="/lscratch/$USER/job$JOBTAG"; else WORK="$SCRATCH_BASE/job$JOBTAG"; fi
mkdir -p "$WORK" "$LOG_DIR"
export TMPDIR="$WORK"
export LH_N_CPU="${CPUS:-1}"            # read by evaluation/scorer_ablation.py (threads of the C++ program)
export OMP_NUM_THREADS="${CPUS:-1}"
trap 'cd /; rm -rf "$WORK"' EXIT         # aborted jobs do not clean scratch on this cluster, so we always do

echo "job $JOBTAG on $(hostname) at $(date)"
echo "cpus requested: ${CPUS:-1}; cores on this node: $(nproc --all); $(grep -m1 'model name' /proc/cpuinfo 2>/dev/null || true)"

# Compiled inside the job so that -march=native matches the node that runs it.
build_binary() {
  if [ -n "${LH_PREBUILT:-}" ] && [ -x "$LH_PREBUILT" ]; then export LH_BIN="$LH_PREBUILT"; echo "using prebuilt $LH_BIN"; return; fi
  if ! g++ -std=c++17 -fopenmp "$LH_ROOT/mycode/lexic_hash.cpp" -o "$WORK/lexichash" -O3 -march=native -lz 2>"$WORK/build.err"; then
    # no zlib headers on the node: use the ones that ship with the python (anaconda) module
    PYP="$(python3 -c 'import sys; print(sys.base_prefix)')"
    echo "plain build failed ($(head -c 200 "$WORK/build.err" | tr '\n' ' ')); retrying with zlib from $PYP"
    g++ -std=c++17 -fopenmp "$LH_ROOT/mycode/lexic_hash.cpp" -o "$WORK/lexichash" -O3 -march=native \
        -I"$PYP/include" -L"$PYP/lib" -Wl,-rpath,"$PYP/lib" -lz
  fi
  export LH_BIN="$WORK/lexichash"
  echo "built $LH_BIN"
}
