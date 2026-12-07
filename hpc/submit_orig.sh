#!/bin/bash
# The authors' original MinHash (and optionally LexicHash) on the 41 NCTC sets, a few long jobs instead of 41 short ones
# (Aqua allows about 20 queued jobs per user).
#   hpc/submit_orig.sh [--upstream DIR] [--groups 4] [--cpus 20] [--walltime 24:00:00] [--only "NAME ..."]
#                      [--ks "7 8 ... 16"] [--mh-hashes "100"] [--lh-hashes ""]
# Each job runs its share of the data sets one after another; finished (method, hashes, k) rows are skipped on a rerun.
# Results: ~/lh_results/original/<data set>.csv. DRY_RUN=1 shows the qsub lines.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/site.env"
UP="$HOME/LexicHash_upstream"; G=4; CPUS=20; WALL=24:00:00; ONLY=""; KS="7 8 9 10 11 12 13 14 15 16"; MHH="100"; LHH=""
while [ $# -gt 0 ]; do
  case "$1" in
    --upstream) UP="$2"; shift 2 ;;
    --groups) G="$2"; shift 2 ;;
    --cpus) CPUS="$2"; shift 2 ;;
    --walltime) WALL="$2"; shift 2 ;;
    --only) ONLY="$2"; shift 2 ;;
    --ks) KS="$2"; shift 2 ;;
    --mh-hashes) MHH="$2"; shift 2 ;;
    --lh-hashes) LHH="$2"; shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done
[ -s "$UP/run_module.py" ] || { echo "no upstream checkout at $UP (copy it from the Mac: see hpc/README.md section H)" >&2; exit 2; }
if [ -n "$ONLY" ]; then names="$ONLY"; else names="$(ls "$SJS_DIR/filtered_fasta/" | sed -n 's/_reads\.fasta$//p' | sort)"; fi
set -- $names; n=$#; per=$(( (n + G - 1) / G )); g=0
while [ $# -gt 0 ]; do
  g=$((g+1)); chunk=""
  for _ in $(seq 1 $per); do [ $# -gt 0 ] || break; chunk="$chunk $1"; shift; done
  "$HERE/submit.sh" job_orig.sh "orig_g$g" "$CPUS" "$WALL" --mem 32gb DATASETS="${chunk# }" UPSTREAM="$UP" MH_KS="$KS" MH_HASHES="$MHH" LH_HASHES="$LHH"
done
echo "submitted $g job(s) for $n data set(s)"
