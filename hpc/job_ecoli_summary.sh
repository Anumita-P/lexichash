#!/bin/bash
# Table and figure from all finished E. coli runs (reads $ECOLI_DIR/results/*.csv).
source "${LH_JOB_ENV:?not set: submit this through hpc/submit.sh}"; source "$LH_ROOT/hpc/common.sh"
cd "$LH_ROOT"
python3 evaluation/ecoli_runtime_benchmark.py summary --work-dir "$ECOLI_DIR"
