#!/bin/bash
# One simulated data set: PBSIM3 reads from one reference genome (both strands), the same reads turned to the reference
# strand (control), then evaluation/scorer_ablation.py on both. Variables (from submit_simulate.sh):
#   GENOME (FASTA path)  GNAME (short name)  SIM_SEED  DEPTH  SEEDS  ALPHAS  N_HASH  FORCE  [SIM_METHOD SIM_MODEL SIM_SAMPLE]
#   SIM_OUT (results subfolder, default sim_rc)
source "${LH_JOB_ENV:?not set: submit this through hpc/submit.sh}"; source "$LH_ROOT/hpc/common.sh"
: "${GENOME:?}"; : "${GNAME:?}"; SIM_SEED="${SIM_SEED:-1}"; DEPTH="${DEPTH:-3}"; SEEDS="${SEEDS:-1 2 3}"; ALPHAS="${ALPHAS:-5}"
N_HASH="${N_HASH:-500}"; SIM_METHOD="${SIM_METHOD:-errhmm}"
[ -s "$GENOME" ] || { echo "missing genome $GENOME"; exit 1; }
[ -x "$PBSIM" ] || { echo "missing PBSIM at $PBSIM (run hpc/build_pbsim.sh)"; exit 1; }
SIM_MODEL="${SIM_MODEL:-$PBSIM_DATA/ERRHMM-SEQUEL.model}"
TAG="${GNAME}_s${SIM_SEED}"
OUT="$RESULTS_DIR/${SIM_OUT:-sim_rc}"; mkdir -p "$OUT"
if [ "${FORCE:-0}" != 1 ] && [ -s "$OUT/${TAG}_mixed_summary.csv" ] && [ -s "$OUT/${TAG}_fwd_summary.csv" ]; then
  echo "result exists for $TAG, skipped"; exit 0
fi
build_binary
cd "$LH_ROOT"
case "$SIM_METHOD" in
  errhmm) METHOD_ARGS=(--method errhmm --errhmm "$SIM_MODEL") ;;
  sample) METHOD_ARGS=(--method sample --sample "${SIM_SAMPLE:?SIM_SAMPLE (a real FASTQ) is needed for method sample}") ;;
  *) echo "SIM_METHOD must be errhmm or sample"; exit 2 ;;
esac
python3 evaluation/simulate_reads.py --genome "$GENOME" --out-prefix "$WORK/$TAG" --pbsim "$PBSIM" \
  "${METHOD_ARGS[@]}" --depth "$DEPTH" --seed "$SIM_SEED"
for v in mixed fwd; do
  if [ "$v" = mixed ]; then R="$WORK/${TAG}_reads.fasta.gz"; G="$WORK/${TAG}_ground_truth.txt"
  else R="$WORK/${TAG}_fwd_reads.fasta.gz"; G="$WORK/${TAG}_fwd_ground_truth.txt"; fi
  echo "== scorer ablation on $TAG ($v) ($(date))"
  # shellcheck disable=SC2086
  python3 evaluation/scorer_ablation.py --cpp-bin "$LH_BIN" --fasta "$R" --gt "$G" --n-hash "$N_HASH" \
    --seeds $SEEDS --rc-seeds $SEEDS --alphas $ALPHAS --out "$WORK/${TAG}_$v"
  [ -s "$WORK/${TAG}_${v}_summary.csv" ] || { echo "ERROR: no summary for $TAG ($v)" >&2; exit 1; }
done
# small files only (the read FASTAs stay in scratch and are removed; they are reproducible from genome + seed)
cp "$WORK/${TAG}_truth_summary.json" "$WORK/${TAG}_reads.tsv" "$WORK/${TAG}_ground_truth.txt" "$OUT/"
cp "$WORK/${TAG}_mixed.csv" "$WORK/${TAG}_mixed_summary.csv" "$WORK/${TAG}_fwd.csv" "$WORK/${TAG}_fwd_summary.csv" "$OUT/"
echo "done $TAG at $(date)"
