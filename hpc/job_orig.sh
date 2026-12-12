#!/bin/bash
# The LexicHash authors' ORIGINAL code (upstream commit 39eb919, unmodified, in $UPSTREAM) on a list of NCTC data sets.
# Variables (from submit_orig.sh): DATASETS  UPSTREAM  MH_KS  MH_HASHES  LH_HASHES
source "${LH_JOB_ENV:?not set: submit this through hpc/submit.sh}"; source "$LH_ROOT/hpc/common.sh"
: "${DATASETS:?}"; : "${UPSTREAM:?}"
MH_KS="${MH_KS:-7 8 9 10 11 12 13 14 15 16}"; MH_HASHES="${MH_HASHES:-100}"; LH_HASHES="${LH_HASHES:-}"
[ -s "$UPSTREAM/run_module.py" ] || { echo "missing $UPSTREAM/run_module.py (copy the upstream checkout first)"; exit 1; }
cd "$LH_ROOT"
OUT="$RESULTS_DIR/original"; mkdir -p "$OUT/gt"
for d in $DATASETS; do
  echo "== $d ($(date))"
  python3 evaluation/prepare_nctc.py --sjs-repo "$SJS_DIR" --out-dir "$OUT/gt" --datasets "$d" >/dev/null
  # shellcheck disable=SC2086
  python3 evaluation/run_original.py --upstream "$UPSTREAM" --fasta "$SJS_DIR/filtered_fasta/${d}_reads.fasta" --gt "$OUT/gt/$d.txt" \
    --name "$d" --lexichash-hashes $LH_HASHES --minhash-hashes $MH_HASHES --minhash-ks $MH_KS --threads "$CPUS" --out "$OUT/$d.csv" \
    || echo "FAILED: $d"
done
echo "== finished ($(date))"
