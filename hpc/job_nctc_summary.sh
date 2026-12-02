#!/bin/bash
# Tables and figure over all finished NCTC data sets (light job: one core, a few minutes).
source "${LH_JOB_ENV:?not set: submit this through hpc/submit.sh}"; source "$LH_ROOT/hpc/common.sh"
cd "$LH_ROOT"
# shellcheck disable=SC2086
python3 evaluation/multi_dataset_eval.py --cpp-bin /bin/true --sjs-repo "$SJS_DIR" --out-dir "$RESULTS_DIR/multi_nctc" \
  --alphas ${ALPHAS:-5} --summarize-only
ls -l "$RESULTS_DIR/multi_nctc"
