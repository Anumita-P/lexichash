#!/bin/bash
# One job per (reference genome, simulation seed) for the reverse-complement test with simulated reads.
#   hpc/submit_simulate.sh [--genomes DIR] [--sim-seeds "1 2 3"] [--depth 3] [--seeds "1 2 3"] [--alphas "5"]
#                          [--n-hash 500] [--cpus 8] [--walltime HH:MM:SS] [--method errhmm|sample] [--sample FASTQ] [--force]
#                          [--out-dir sim_rc]   (results subfolder of RESULTS_DIR; use a new one for a new depth or alpha set)
# DIR holds the reference genomes (*.fa, *.fasta, *.fna; the file name without extension is the data set name).
# Finished (genome, seed) pairs are skipped; DRY_RUN=1 shows what would be submitted.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/site.env"; source "$HERE/lib.sh"
GDIR="$SIM_GENOME_DIR"; SIMSEEDS="1 2 3"; DEPTH=3; SEEDS="1 2 3"; ALPHAS="5"; N_HASH=500; CPUS="$CPUS_NCTC"; WALL="$WALL_SIM"
METHOD=errhmm; SAMPLE=""; FORCE=0; SIMOUT=sim_rc
while [ $# -gt 0 ]; do
  case "$1" in
    --genomes) GDIR="$2"; shift 2 ;;
    --sim-seeds) SIMSEEDS="$2"; shift 2 ;;
    --depth) DEPTH="$2"; shift 2 ;;
    --seeds) SEEDS="$2"; shift 2 ;;
    --alphas) ALPHAS="$2"; shift 2 ;;
    --n-hash) N_HASH="$2"; shift 2 ;;
    --cpus) CPUS="$2"; shift 2 ;;
    --walltime) WALL="$2"; shift 2 ;;
    --method) METHOD="$2"; shift 2 ;;
    --sample) SAMPLE="$2"; shift 2 ;;
    --force) FORCE=1; shift ;;
    --out-dir) SIMOUT="$2"; shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
[ -x "$PBSIM" ] || { echo "PBSIM not found at $PBSIM: run hpc/build_pbsim.sh first" >&2; exit 1; }
shopt -s nullglob
files=("$GDIR"/*.fa "$GDIR"/*.fasta "$GDIR"/*.fna)
[ ${#files[@]} -gt 0 ] || { echo "no genomes (*.fa, *.fasta, *.fna) in $GDIR" >&2; exit 1; }
n=0; skipped=0; hit_limit=0
for f in "${files[@]}"; do
  g="$(basename "$f")"; g="${g%.*}"
  for s in $SIMSEEDS; do
    if [ "$FORCE" != 1 ] && [ -s "$RESULTS_DIR/$SIMOUT/${g}_s${s}_mixed_summary.csv" ] && [ -s "$RESULTS_DIR/$SIMOUT/${g}_s${s}_fwd_summary.csv" ]; then
      skipped=$((skipped+1)); continue
    fi
    if ! out="$("$HERE/submit.sh" job_simulate.sh "sim_${g}_$s" "$CPUS" "$WALL" --mem "$MEM_NCTC" \
          GENOME="$f" GNAME="$g" SIM_SEED="$s" DEPTH="$DEPTH" SEEDS="$SEEDS" ALPHAS="$ALPHAS" N_HASH="$N_HASH" \
          SIM_METHOD="$METHOD" SIM_SAMPLE="$SAMPLE" FORCE="$FORCE" SIM_OUT="$SIMOUT" 2>&1)"; then
      echo "$out" >&2
      if echo "$out" | grep -qi "per-user limit"; then hit_limit=1; break 2; fi
      exit 1
    fi
    n=$((n+1))
  done
done
echo "submitted $n job(s), skipped $skipped (genome, seed) pair(s) with existing results" >&2
[ "$hit_limit" = 1 ] && echo "queue limit reached: run this same command again when some jobs have finished" >&2
echo "watch with: qstat -an" >&2
