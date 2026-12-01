#!/bin/bash
# E. coli SRR11434956: download (if missing) and filter reads with average error rate >= 0.3 -> $ECOLI_DIR/filtered.fasta
# Variable (optional): ECOLI_FASTQ  (default $ECOLI_DIR/SRR11434956_subreads.fastq.gz)
source "${LH_JOB_ENV:?not set: submit this through hpc/submit.sh}"; source "$LH_ROOT/hpc/common.sh"
mkdir -p "$ECOLI_DIR/results"
FASTQ="${ECOLI_FASTQ:-$ECOLI_DIR/SRR11434956_subreads.fastq.gz}"
if [ ! -s "$FASTQ" ]; then
  echo "fastq not found, trying to download it (compute nodes often have no internet access)"
  wget -c -O "$FASTQ" "$ECOLI_URL" || { echo "DOWNLOAD FAILED. Copy the file to $FASTQ with scp, see hpc/README.md"; exit 1; }
fi
echo "checking the gzip file ..."
gzip -t "$FASTQ" || { echo "the file is damaged or incomplete (expected 2484093952 bytes); fix with: wget -c -O $FASTQ <url>"; exit 1; }
cd "$LH_ROOT"
python3 evaluation/ecoli_runtime_benchmark.py prepare --fastq "$FASTQ" --out-dir "$ECOLI_DIR"
ls -l "$ECOLI_DIR"
