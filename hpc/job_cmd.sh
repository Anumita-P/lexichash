#!/bin/bash
# Run any command inside the prepared environment (module load, venv, compiled binary in $LH_BIN).
# Variable: LH_CMD  (a shell command line, run from the repository root)
source "${LH_JOB_ENV:?not set: submit this through hpc/submit.sh}"; source "$LH_ROOT/hpc/common.sh"
: "${LH_CMD:?}"
build_binary
cd "$LH_ROOT"
echo "running: $LH_CMD"
bash -c "$LH_CMD"
