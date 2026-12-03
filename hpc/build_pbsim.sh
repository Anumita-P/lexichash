#!/bin/bash
# Compile PBSIM3 (read simulator, GPL) from its source folder; run once on the login node.
#   hpc/build_pbsim.sh [SOURCE_DIR]        default: $PBSIM_SRC (a clone of https://github.com/yukiteruono/pbsim3)
# The login node has no GitHub access (git hangs): clone on the Mac and copy the folder, e.g.
#   git clone https://github.com/yukiteruono/pbsim3 && scp -P 40826 -r pbsim3 be22b004@aqua.iitm.ac.in:
# Result: $PBSIM (the executable) and $PBSIM_DATA (the model files, found next to the source).
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/site.env"; source "$HERE/lib.sh"
SRC="${1:-$PBSIM_SRC}"
[ -f "$SRC/src/pbsim.cpp" ] || { echo "no $SRC/src/pbsim.cpp: copy the pbsim3 source folder there first" >&2; exit 1; }
load_modules
mkdir -p "$(dirname "$PBSIM")"
# one source file; the package's configure step is not needed (and fails on some systems)
g++ -O2 -o "$PBSIM" "$SRC/src/pbsim.cpp" -static-libstdc++ -static-libgcc -lz
[ -d "$PBSIM_DATA" ] || { mkdir -p "$(dirname "$PBSIM_DATA")"; cp -r "$SRC/data" "$PBSIM_DATA"; }
"$PBSIM" 2>&1 | head -3 || true
echo "built $PBSIM; models in $PBSIM_DATA: $(ls "$PBSIM_DATA" | tr '\n' ' ')"
