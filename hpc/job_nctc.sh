#!/bin/bash
# One NCTC data set. Variables (from submit_nctc.sh): DATASET EVALS SEEDS ALPHAS N_HASH FORCE
source "${LH_JOB_ENV:?not set: submit this through hpc/submit.sh}"; source "$LH_ROOT/hpc/common.sh"
: "${DATASET:?}"; EVALS="${EVALS:-scorer}"; SEEDS="${SEEDS:-1 2 3}"; ALPHAS="${ALPHAS:-5}"; N_HASH="${N_HASH:-500}"
FASTA="$SJS_DIR/filtered_fasta/${DATASET}_reads.fasta"
[ -s "$FASTA" ] || { echo "missing $FASTA (run hpc/setup_env.sh)"; exit 1; }
build_binary
cd "$LH_ROOT"
OUT="$RESULTS_DIR/multi_nctc"
mkdir -p "$OUT" "$RESULTS_DIR/mask_nctc" "$RESULTS_DIR/multiscale_nctc" "$RESULTS_DIR/minhash_nctc"
# 0-based ground truth for this data set (cheap; also needed by the mask and multi-scale runs)
python3 evaluation/prepare_nctc.py --sjs-repo "$SJS_DIR" --out-dir "$OUT/gt" --datasets "$DATASET"
GT="$OUT/gt/$DATASET.txt"
for ev in $EVALS; do
  if [ "${FORCE:-0}" != 1 ] && nctc_eval_done "$ev" "$DATASET"; then echo "== $ev: result exists, skipped"; continue; fi
  echo "== $ev on $DATASET ($(date))"
  case "$ev" in
    scorer)
      # shellcheck disable=SC2086
      python3 evaluation/multi_dataset_eval.py --cpp-bin "$LH_BIN" --sjs-repo "$SJS_DIR" --out-dir "$OUT" \
        --datasets "$DATASET" --seeds $SEEDS --alphas $ALPHAS --n-hash "$N_HASH" --run-only ;;
    mask)
      # shellcheck disable=SC2086
      python3 evaluation/mask_ablation.py --cpp-bin "$LH_BIN" --fasta "$FASTA" --gt "$GT" --n-hash "$N_HASH" \
        --seeds $SEEDS --alphas $ALPHAS --out "$RESULTS_DIR/mask_nctc/$DATASET" ;;
    multiscale)
      # shellcheck disable=SC2086
      python3 evaluation/multiscale_eval.py --fasta "$FASTA" --gt "$GT" --seeds $SEEDS --procs "$CPUS" \
        --out "$RESULTS_DIR/multiscale_nctc/$DATASET" ;;
    minhash)
      # MinHash baseline (original pairing and scoring code, vectorised sketching); k values in MH_KS
      # shellcheck disable=SC2086
      python3 evaluation/minhash_baseline.py --fasta "$FASTA" --gt "$GT" --name "$DATASET" --ks ${MH_KS:-10 12 14 16 20} \
        --seeds $SEEDS --n-hash "$N_HASH" --procs "$CPUS" --out "$RESULTS_DIR/minhash_nctc/$DATASET.csv" ;;
  esac
  # the Python scripts print errors for a failed C++ run but may still exit with 0: a missing result file is a failed job
  nctc_eval_done "$ev" "$DATASET" || { echo "ERROR: no result file for '$ev' on $DATASET" >&2; exit 1; }
done
echo "done $DATASET at $(date)"
