#!/bin/bash
# One job of batch 31 (evaluation/PLAN_batch31.md). Variables (from submit_batch31.sh):
#   TASK = e1 | grid | nctc | real | tolerant_nctc | tolerant_grid        SEEDS  MODES  FORCE  N_HASH
#   grid / tolerant_grid: DESIGN (e2 e3 e4)  SIMS (simulation seeds)  [GENOME]  [FULL=1]  [NREADS]   e1: [SMALL=1]
#   nctc / tolerant_nctc: DATASET          real: SETS_DIR NAME (uses the _fwd copy)
# Results (small files only) go to $RESULTS_DIR/batch31/<task folder>/; simulated and reduced reads stay in scratch.
source "${LH_JOB_ENV:?not set: submit this through hpc/submit_batch31.sh}"; source "$LH_ROOT/hpc/common.sh"
: "${TASK:?}"; SEEDS="${SEEDS:-1 2 3}"; MODES="${MODES:-raw hpc cap2}"; N_HASH="${N_HASH:-500}"
OUT="$RESULTS_DIR/batch31"; mkdir -p "$OUT"
build_binary
cd "$LH_ROOT"
case "$TASK" in
  e1)
    D="$OUT/e1"; mkdir -p "$D"
    if [ "${FORCE:-0}" != 1 ] && [ -s "$D/pair_curves_summary.md" ]; then echo "result exists, skipped"; exit 0; fi
    # shellcheck disable=SC2086
    SM=(); [ "${SMALL:-0}" = 1 ] && SM=(--errors 0.1 --sub-shares 0.0 1.0 --n 100 --n-null 5000)
    python3 evaluation/pair_error_curves.py run --cpp-bin "$LH_BIN" --out "$WORK/pair_curves" --seeds $SEEDS --n-hash "$N_HASH" ${SM[@]+"${SM[@]}"}
    python3 evaluation/pair_error_curves.py summary --out "$WORK/pair_curves" > /dev/null
    cp "$WORK"/pair_curves_*.csv "$WORK/pair_curves_summary.md" "$D/"
    ;;
  grid)
    : "${DESIGN:?}"; : "${SIMS:?}"; D="$OUT/$DESIGN"; mkdir -p "$D"
    G=(); [ -n "${GENOME:-}" ] && G=(--genome "$GENOME"); F=(); [ "${FULL:-0}" = 1 ] && F=(--full)
    NR=(--n-reads "${NREADS:-1000}")
    # shellcheck disable=SC2086
    python3 evaluation/make_error_grid.py --design "$DESIGN" --out-dir "$WORK/sim" --sim-seeds $SIMS "${NR[@]}" ${G[@]+"${G[@]}"} ${F[@]+"${F[@]}"}
    # shellcheck disable=SC2086
    python3 evaluation/reduction_study.py run --cpp-bin "$LH_BIN" --manifest "$WORK/sim/manifest.tsv" --out-dir "$WORK/res" \
      --modes $MODES --seeds $SEEDS --alphas 5 --n-hash "$N_HASH"
    cp "$WORK"/res/* "$D/"; cp "$WORK"/sim/*_truth_summary.json "$WORK/sim/manifest.tsv" "$D/" 2>/dev/null || true
    ;;
  nctc)
    : "${DATASET:?}"; D="$OUT/nctc"; mkdir -p "$D"
    FASTA="$SJS_DIR/filtered_fasta/${DATASET}_reads.fasta"; [ -s "$FASTA" ] || { echo "missing $FASTA"; exit 1; }
    python3 evaluation/prepare_nctc.py --sjs-repo "$SJS_DIR" --out-dir "$RESULTS_DIR/multi_nctc/gt" --datasets "$DATASET"
    printf '%s\t%s\t%s\tnctc\n' "$DATASET" "$FASTA" "$RESULTS_DIR/multi_nctc/gt/$DATASET.txt" > "$WORK/manifest.tsv"
    # shellcheck disable=SC2086
    python3 evaluation/reduction_study.py run --cpp-bin "$LH_BIN" --manifest "$WORK/manifest.tsv" --out-dir "$WORK/res" --modes $MODES --seeds $SEEDS --alphas 5 --n-hash "$N_HASH"
    cp "$WORK"/res/* "$D/"
    ;;
  real)
    : "${SETS_DIR:?}"; : "${NAME:?}"; D="$OUT/real"; mkdir -p "$D"
    for f in "${NAME}_fwd_reads.fasta" "${NAME}_fwd.txt"; do [ -s "$SETS_DIR/$f" ] || { echo "missing $SETS_DIR/$f"; exit 1; }; done
    GRP="${GROUP:-real}"
    printf '%s\t%s\t%s\t%s\n' "$NAME" "$SETS_DIR/${NAME}_fwd_reads.fasta" "$SETS_DIR/${NAME}_fwd.txt" "$GRP" > "$WORK/manifest.tsv"
    # shellcheck disable=SC2086
    python3 evaluation/reduction_study.py run --cpp-bin "$LH_BIN" --manifest "$WORK/manifest.tsv" --out-dir "$WORK/res" --modes $MODES --seeds $SEEDS --alphas 5 --n-hash "$N_HASH"
    cp "$WORK"/res/* "$D/"
    ;;
  tolerant_nctc)
    : "${DATASET:?}"; D="$OUT/tolerant"; mkdir -p "$D"
    python3 evaluation/prepare_nctc.py --sjs-repo "$SJS_DIR" --out-dir "$RESULTS_DIR/multi_nctc/gt" --datasets "$DATASET"
    # shellcheck disable=SC2086
    python3 evaluation/tolerant_match.py evaluate --cpp-bin "$LH_BIN" --fasta "$SJS_DIR/filtered_fasta/${DATASET}_reads.fasta" \
      --gt "$RESULTS_DIR/multi_nctc/gt/$DATASET.txt" --out "$WORK/$DATASET" --seeds $SEEDS --alpha 5 --n-hash "$N_HASH"
    cp "$WORK/$DATASET.csv" "$WORK/${DATASET}_summary.csv" "$D/"
    ;;
  tolerant_grid)
    : "${DESIGN:=e4}"; : "${SIMS:?}"; D="$OUT/tolerant"; mkdir -p "$D"
    G=(); [ -n "${GENOME:-}" ] && G=(--genome "$GENOME"); F=(); [ "${FULL:-0}" = 1 ] && F=(--full)
    NR=(--n-reads "${NREADS:-1000}")
    # shellcheck disable=SC2086
    python3 evaluation/make_error_grid.py --design "$DESIGN" --out-dir "$WORK/sim" --sim-seeds $SIMS "${NR[@]}" ${G[@]+"${G[@]}"} ${F[@]+"${F[@]}"}
    while IFS=$'\t' read -r label fa gt group; do
      # shellcheck disable=SC2086
      python3 evaluation/tolerant_match.py evaluate --cpp-bin "$LH_BIN" --fasta "$fa" --gt "$gt" --out "$WORK/tol_$label" --seeds $SEEDS --alpha 5 --n-hash "$N_HASH"
      cp "$WORK/tol_$label.csv" "$WORK/tol_${label}_summary.csv" "$D/"
    done < "$WORK/sim/manifest.tsv"
    ;;
  *) echo "unknown TASK $TASK"; exit 2 ;;
esac
echo "done $TASK at $(date)"
