#!/bin/bash
# Functions shared by the submit scripts and the job scripts.

# nctc_eval_done EVAL DATASET  -> succeeds if the result file of this evaluation already exists
nctc_eval_done() {
  local ev="$1" name="$2"
  case "$ev" in
    scorer)     [ -s "$RESULTS_DIR/multi_nctc/runs/$name.csv" ] && [ -s "$RESULTS_DIR/multi_nctc/runs/${name}_summary.csv" ] ;;
    mask)       [ -s "$RESULTS_DIR/mask_nctc/$name.csv" ] ;;
    multiscale) [ -s "$RESULTS_DIR/multiscale_nctc/$name.csv" ] ;;
    *) echo "unknown evaluation '$ev' (use scorer, mask or multiscale)" >&2; return 2 ;;
  esac
}
