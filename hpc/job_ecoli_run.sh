#!/bin/bash
# ONE (method, size) of the E. coli runtime benchmark, on one CPU (cpp_tN: N threads). Variables: METHOD (cpp|py_lexichash|py_minhash|cpp_tN|py_lexichash_tN) SIZE
# CPU time and peak memory are taken from the kernel's accounting of the child process, so they are valid on a shared
# node, but submit_ecoli.sh asks for the whole node by default so that cache and memory bandwidth are not shared either.
source "${LH_JOB_ENV:?not set: submit this through hpc/submit.sh}"; source "$LH_ROOT/hpc/common.sh"
: "${METHOD:?}"; : "${SIZE:?}"
[ -s "$ECOLI_DIR/filtered.fasta" ] || { echo "missing $ECOLI_DIR/filtered.fasta: run the prepare job first"; exit 1; }
build_binary
cd "$LH_ROOT"
mkdir -p "$ECOLI_DIR/results"
python3 evaluation/ecoli_runtime_benchmark.py run --work-dir "$ECOLI_DIR" \
  --results-csv "$ECOLI_DIR/results/${METHOD}_${SIZE}.csv" --tmp-dir "$WORK" \
  --cpp-bin "$LH_BIN" --py-dir "$LH_ROOT/LexicHash-main" --methods "$METHOD" --sizes "$SIZE"
cat "$ECOLI_DIR/results/${METHOD}_${SIZE}.csv"
