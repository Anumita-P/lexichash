#!/bin/bash
# Sourced at the top of every job script, AFTER the job's variable file:
#     source "${LH_JOB_ENV:?}"; source "$LH_ROOT/hpc/common.sh"
# (PBS runs a copy of the job script from a spool folder, so the repository path must come from the variable file.)
set -euo pipefail
source "$LH_ROOT/hpc/site.env"
source "$LH_ROOT/hpc/lib.sh"

# Module systems often use unset variables; load_modules (lib.sh) relaxes -u while loading.
load_modules
set +u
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
# Run-time libraries: the anaconda module puts its OLD libstdc++/libgomp first in LD_LIBRARY_PATH, but the binary is built by gcc 13
# ("version `GLIBCXX_3.4.32' not found"). So libstdc++ and libgcc are linked statically and the gcc library folder is written into
# the binary as RPATH (--disable-new-dtags: an RPATH is searched before LD_LIBRARY_PATH; a RUNPATH would be searched after it).
build_binary() {
  if [ -n "${LH_PREBUILT:-}" ] && [ -x "$LH_PREBUILT" ]; then export LH_BIN="$LH_PREBUILT"; echo "using prebuilt $LH_BIN"; return; fi
  local GCCLIB RT PYP
  GCCLIB="$(dirname "$(g++ -print-file-name=libstdc++.so)")"
  RT=(-static-libstdc++ -static-libgcc -Wl,--disable-new-dtags)
  case "$GCCLIB" in /*) RT+=(-Wl,-rpath,"$GCCLIB") ;; esac
  if ! g++ -std=c++17 -fopenmp "$LH_ROOT/mycode/lexic_hash.cpp" -o "$WORK/lexichash" -O3 -march=native "${RT[@]}" -lz 2>"$WORK/build.err"; then
    # no zlib headers on the node: use the ones that ship with the python (anaconda) module
    PYP="$(python3 -c 'import sys; print(sys.base_prefix)')"
    echo "plain build failed ($(head -c 200 "$WORK/build.err" | tr '\n' ' ')); retrying with zlib from $PYP"
    g++ -std=c++17 -fopenmp "$LH_ROOT/mycode/lexic_hash.cpp" -o "$WORK/lexichash" -O3 -march=native "${RT[@]}" \
        -I"$PYP/include" -L"$PYP/lib" -Wl,-rpath,"$PYP/lib" -lz
  fi
  export LH_BIN="$WORK/lexichash"
  echo "built $LH_BIN; libraries: $(ldd "$LH_BIN" 2>&1 | grep -E 'libgomp|libz|libstdc|not found' | sed 's/(0x[0-9a-f]*)//' | tr -s ' \t\n' ' ')"
  if ldd "$LH_BIN" 2>&1 | grep -q "not found"; then echo "ERROR: missing library"; return 1; fi
  return 0
}
