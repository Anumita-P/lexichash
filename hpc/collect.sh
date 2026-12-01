#!/bin/bash
# Pack the small result files into ONE archive to copy to your laptop (the raw data stay on the cluster).
#   bash hpc/collect.sh        then, on your laptop:  scp -P 40826 be22b004@aqua.iitm.ac.in:lh_results_*.tar.gz .
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"; source "$HERE/site.env"
OUT="$HOME/lh_results_$(date +%Y%m%d_%H%M).tar.gz"
T="$(mktemp -d)"; mkdir -p "$T/lh_results" "$T/ecoli"
cp -r "$RESULTS_DIR"/. "$T/lh_results/" 2>/dev/null || true
cp -r "$ECOLI_DIR"/results "$T/ecoli/" 2>/dev/null || true
cp "$ECOLI_DIR"/runtime_summary.md "$ECOLI_DIR"/runtime_scaling.png "$ECOLI_DIR"/prepare.txt "$ECOLI_DIR"/runtime_results.csv "$T/ecoli/" 2>/dev/null || true
find "$T" -name '*.fasta' -delete
tar czf "$OUT" -C "$T" .
rm -rf "$T"
ls -l "$OUT"
