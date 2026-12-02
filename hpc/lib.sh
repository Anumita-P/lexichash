#!/bin/bash
# Functions shared by the submit scripts and the job scripts.

# nctc_eval_done EVAL DATASET  -> succeeds if the result file of this evaluation already exists
nctc_eval_done() {
  local ev="$1" name="$2"
  case "$ev" in
    scorer)     [ -s "$RESULTS_DIR/multi_nctc/runs/$name.csv" ] && [ -s "$RESULTS_DIR/multi_nctc/runs/${name}_summary.csv" ] ;;
    mask)       [ -s "$RESULTS_DIR/mask_nctc/$name.csv" ] ;;
    multiscale) [ -s "$RESULTS_DIR/multiscale_nctc/$name.csv" ] ;;
    minhash)    [ -s "$RESULTS_DIR/minhash_nctc/$name.csv" ] ;;
    *) echo "unknown evaluation '$ev' (use scorer, mask, multiscale or minhash)" >&2; return 2 ;;
  esac
}

# load_modules: start from a clean module state, then load $MODULES.
# Why: on Aqua every shell (also a batch job) starts with many modules already loaded (intel2020, gcc920, cuda10.1, ...). Their
# CPATH / LIBRARY_PATH / LD_LIBRARY_PATH make a new g++ pick up the gcc 9.2.0 headers (compile errors in <fenv.h>, <memory>).
load_modules() {
  [ -n "${MODULES// /}" ] || return 0
  set +u
  type module >/dev/null 2>&1 || source /etc/profile.d/modules.sh 2>/dev/null || true
  module purge
  unset CPATH C_INCLUDE_PATH CPLUS_INCLUDE_PATH LIBRARY_PATH   # anything left over that does not come from a module
  local m; for m in $MODULES; do module load "$m"; done
  set -u
}

