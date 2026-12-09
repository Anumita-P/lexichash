#!/bin/bash
# Batch 40: sketch-speed timings on a dedicated Aqua node (repeat of batches 38 and 39 away from the shared sandbox).
# One PART per job, each on a whole node (submit_speed.sh asks for --exclusive) while every program runs on ONE thread:
#   PART=short : unit test, scaling benchmark (evaluation/bench_sketch_scaling.cpp) x REPS, bitmap/sa crossover at
#                100..500 masks x REPS (time_sketch_impls.py --skip-baselines)
#   PART=fullN : repeat N of the batch 38 table: ref, fast, bitmap, sa at 100 and 500 masks, Mash k=12 (100, 500), minimap2 ava-pb
# Variables: PART, SPEED_OUT (results folder), TOOLS_DIR (unpacked Mash and minimap2), REPS (default 3), SPEED_SETS (default: all)
# Resumable: time_sketch_impls.py skips data sets already in its CSV; a finished scaling repeat is not run again.
source "${LH_JOB_ENV:?not set: submit this through hpc/submit_speed.sh}"; source "$LH_ROOT/hpc/common.sh"
: "${PART:?}"; : "${SPEED_OUT:?}"; : "${TOOLS_DIR:?}"
REPS="${REPS:-3}"
mkdir -p "$SPEED_OUT"
MASH="$TOOLS_DIR/mash-Linux64-v2.3/mash"; MM2="$TOOLS_DIR/minimap2-2.31_x64-linux/minimap2"

mapfile -t FASTA < <(ls "$SJS_DIR"/filtered_fasta/*_reads.fasta | sort)
[ -n "${SPEED_SETS:-}" ] && FASTA=("${FASTA[@]:0:$SPEED_SETS}")
echo "${#FASTA[@]} data sets"; [ "${#FASTA[@]}" -gt 0 ] || { echo "no FASTA in $SJS_DIR/filtered_fasta"; exit 1; }

# the machine, for the paper's methods (one file per job)
{
  echo "part: $PART; job: $JOBTAG; date: $(date)"; echo "host: $(hostname)"; uname -a
  echo "code: $(cat "$LH_ROOT/COMMIT" 2>/dev/null || echo unknown)"
  lscpu 2>/dev/null || grep -m1 'model name' /proc/cpuinfo; free -g 2>/dev/null || true
  g++ --version | head -1; python3 --version
  "$MASH" --version 2>&1 | sed 's/^/mash /'; "$MM2" --version 2>&1 | sed 's/^/minimap2 /'
} > "$SPEED_OUT/machine_${PART}.txt" 2>&1

build_binary
# the two extra C++ programs, with the same flags as build_binary (static libstdc++, -march=native for this node)
build_extra() { # SRC OUT
  local GCCLIB RT PYP
  GCCLIB="$(dirname "$(g++ -print-file-name=libstdc++.so)")"
  RT=(-static-libstdc++ -static-libgcc -Wl,--disable-new-dtags); case "$GCCLIB" in /*) RT+=(-Wl,-rpath,"$GCCLIB") ;; esac
  g++ -std=c++17 -fopenmp "$1" -o "$2" -O3 -march=native "${RT[@]}" -lz 2>/dev/null || {
    PYP="$(python3 -c 'import sys; print(sys.base_prefix)')"
    g++ -std=c++17 -fopenmp "$1" -o "$2" -O3 -march=native "${RT[@]}" -I"$PYP/include" -L"$PYP/lib" -Wl,-rpath,"$PYP/lib" -lz; }
}
cd "$LH_ROOT"
export OMP_NUM_THREADS=1

case "$PART" in
  short)
    build_extra tests/test_sketch_impl.cpp "$WORK/test_sketch_impl"
    "$WORK/test_sketch_impl" | tee "$SPEED_OUT/unit_test.txt"
    grep -q "ALL PASS" "$SPEED_OUT/unit_test.txt" || { echo "unit test failed: no timings"; exit 1; }
    build_extra evaluation/bench_sketch_scaling.cpp "$WORK/bench"
    for r in $(seq 1 "$REPS"); do
      f="$SPEED_OUT/scaling_timing_r$r.csv"
      if [ -s "$f" ] && [ "$(wc -l < "$f")" -gt 100 ]; then echo "scaling repeat $r done"; continue; fi
      st=/dev/null; [ "$r" = 1 ] && st="$SPEED_OUT/scaling_stats.csv"
      "$WORK/bench" --out "$f.part" --stats "$st" --masks 100 --min_time 0.3 --fasta "$SJS_DIR/filtered_fasta/NCTC1080_reads.fasta" \
        2> "$SPEED_OUT/scaling_r$r.log"
      mv "$f.part" "$f"
    done
    for r in $(seq 1 "$REPS"); do
      python3 evaluation/time_sketch_impls.py --cpp-bin "$LH_BIN" --impl bitmap sa --n-hash 100 200 300 400 500 --skip-baselines \
        --out "$SPEED_OUT/crossover_r$r.csv" --fasta "${FASTA[@]}"
    done ;;
  full[0-9]*)
    r="${PART#full}"
    [ -x "$MASH" ] && [ -x "$MM2" ] || { echo "Mash or minimap2 missing in $TOOLS_DIR: run hpc/setup_speed_tools.sh"; exit 1; }
    python3 evaluation/time_sketch_impls.py --cpp-bin "$LH_BIN" --mash "$MASH" --minimap2 "$MM2" --impl ref fast bitmap sa \
      --n-hash 100 500 --out "$SPEED_OUT/timing_full_r$r.csv" --fasta "${FASTA[@]}" ;;
  *) echo "unknown PART $PART (short, full1, full2, ...)"; exit 2 ;;
esac
touch "$SPEED_OUT/done_${PART}"
echo "done $PART at $(date)"
