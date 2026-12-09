#!/bin/bash
# Batch 40: unpack the official Mash 2.3 and minimap2 2.31 Linux binaries for the speed timings (Aqua cannot reach GitHub, so
# tools/speed_aqua.sh downloads them on the Mac and copies them to the Aqua home folder first).
#   bash hpc/setup_speed_tools.sh [FOLDER_WITH_THE_TARBALLS]      (default: the home folder)
set -euo pipefail
SRC="${1:-$HOME}"; TOOLS_DIR="${TOOLS_DIR:-$HOME/lh_speed_tools}"
MASH_TAR=mash-Linux64-v2.3.tar
MM2_TAR=minimap2-2.31_x64-linux.tar.bz2
# sha256 of the files from github.com/marbl/Mash/releases/tag/v2.3 and github.com/lh3/minimap2/releases/tag/v2.31 (9 Dec 2026)
MASH_SHA=543a9b8b3e60a05a374e7566cc9f4838df186a80b4f16cd69e812841d0ba6582
MM2_SHA=300bc287f05eb890c6211fa7db043ce98320a401621fadd1cfdbeabd1a6e4ab5
mkdir -p "$TOOLS_DIR"
for pair in "$MASH_TAR:$MASH_SHA" "$MM2_TAR:$MM2_SHA"; do
  f="$SRC/${pair%%:*}"; want="${pair#*:}"
  [ -s "$f" ] || { echo "missing $f" >&2; exit 1; }
  got="$(sha256sum "$f" | cut -d' ' -f1)"
  [ "$got" = "$want" ] || { echo "checksum mismatch for $f: $got" >&2; exit 1; }
  tar xf "$f" -C "$TOOLS_DIR"
done
"$TOOLS_DIR/mash-Linux64-v2.3/mash" --version | sed 's/^/mash /'
"$TOOLS_DIR/minimap2-2.31_x64-linux/minimap2" --version | sed 's/^/minimap2 /'
echo "tools ready in $TOOLS_DIR"
