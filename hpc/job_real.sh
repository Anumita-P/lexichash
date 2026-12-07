#!/bin/bash
# One real-read set made by evaluation/prepare_long_reads.py: evaluation/scorer_ablation.py on the reads as sequenced and on the
# forward-strand copy. Variables (from submit_real.sh):
#   SETS_DIR (folder with NAME_reads.fasta, NAME.txt, NAME_fwd_reads.fasta, NAME_fwd.txt, NAME_summary.json, NAME_reads.tsv)
#   NAME  SEEDS  ALPHAS  N_HASH  REAL_OUT (results subfolder)  FORCE
source "${LH_JOB_ENV:?not set: submit this through hpc/submit_real.sh}"; source "$LH_ROOT/hpc/common.sh"
: "${SETS_DIR:?}"; : "${NAME:?}"; SEEDS="${SEEDS:-1 2 3}"; ALPHAS="${ALPHAS:-5 10 20}"; N_HASH="${N_HASH:-500}"
OUT="$RESULTS_DIR/${REAL_OUT:-real_reads}"; mkdir -p "$OUT"
if [ "${FORCE:-0}" != 1 ] && [ -s "$OUT/${NAME}_mixed_summary.csv" ] && [ -s "$OUT/${NAME}_fwd_summary.csv" ]; then
  echo "result exists for $NAME, skipped"; exit 0
fi
for f in "${NAME}_reads.fasta" "${NAME}.txt" "${NAME}_fwd_reads.fasta" "${NAME}_fwd.txt"; do
  [ -s "$SETS_DIR/$f" ] || { echo "missing $SETS_DIR/$f"; exit 1; }
done
build_binary
cd "$LH_ROOT"
for v in mixed fwd; do
  if [ "$v" = mixed ]; then R="$SETS_DIR/${NAME}_reads.fasta"; G="$SETS_DIR/${NAME}.txt"
  else R="$SETS_DIR/${NAME}_fwd_reads.fasta"; G="$SETS_DIR/${NAME}_fwd.txt"; fi
  echo "== scorer ablation on $NAME ($v) ($(date))"
  # shellcheck disable=SC2086
  python3 evaluation/scorer_ablation.py --cpp-bin "$LH_BIN" --fasta "$R" --gt "$G" --n-hash "$N_HASH" \
    --seeds $SEEDS --rc-seeds $SEEDS --alphas $ALPHAS --out "$WORK/${NAME}_$v"
  [ -s "$WORK/${NAME}_${v}_summary.csv" ] || { echo "ERROR: no summary for $NAME ($v)" >&2; exit 1; }
done
cp "$WORK/${NAME}_mixed.csv" "$WORK/${NAME}_mixed_summary.csv" "$WORK/${NAME}_fwd.csv" "$WORK/${NAME}_fwd_summary.csv" "$OUT/"
[ -s "$SETS_DIR/${NAME}_summary.json" ] && cp "$SETS_DIR/${NAME}_summary.json" "$OUT/${NAME}_truth_summary.json"
[ -s "$SETS_DIR/${NAME}_reads.tsv" ] && cp "$SETS_DIR/${NAME}_reads.tsv" "$OUT/"
echo "done $NAME at $(date)"
