#!/bin/bash
# One-time set-up on the Aqua LOGIN node (light work only: a virtual environment and a sparse git clone).
#   cd ~ && git clone https://github.com/Anumita-P/lexichash.git lexichash && cd lexichash && git checkout hpc-scripts
#   bash hpc/setup_env.sh
# If the login node has no internet access, see "No internet" in hpc/README.md.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/site.env"
set +u
if [ -n "${MODULES:-}" ]; then
  type module >/dev/null 2>&1 || source /etc/profile.d/modules.sh 2>/dev/null || true
  for m in $MODULES; do module load "$m"; done
fi
set -u
mkdir -p "$LOG_DIR" "$RESULTS_DIR" "$SCRATCH_BASE"

if [ ! -f "$VENV/bin/activate" ]; then
  # --system-site-packages: reuse numpy, pandas, scipy ... of the anaconda module; only the missing ones (pyfastx) are installed
  python3 -m venv --system-site-packages "$VENV"
fi
# shellcheck disable=SC1091
source "$VENV/bin/activate"
python3 -m pip install --upgrade pip
python3 -m pip install -r "$HERE/requirements.txt"
python3 - <<'PY'
import numpy, pandas, scipy, sklearn, sympy, tqdm, pyfastx, matplotlib
print("python packages ok: numpy", numpy.__version__, "pandas", pandas.__version__)
PY

if [ ! -d "$SJS_DIR/filtered_fasta" ]; then   # already copied in from your laptop? then nothing to clone
  git clone --depth 1 --filter=blob:none --sparse https://github.com/TavorB/spectral_jaccard_similarity.git "$SJS_DIR"
  (cd "$SJS_DIR" && git sparse-checkout set filtered_fasta groundTruths)
fi
echo "reads: $(ls "$SJS_DIR"/filtered_fasta/*_reads.fasta 2>/dev/null | wc -l) fasta, ground truths: $(ls "$SJS_DIR"/groundTruths/*_ground_truth.txt 2>/dev/null | wc -l) (expect 41 and 41)"
echo "compiler check (the jobs compile on the compute node):"
g++ --version | head -1
echo 'zlib header:' ; echo '#include <zlib.h>' | g++ -x c++ -fsyntax-only - && echo ok
echo "disk quota:"; quota 2>/dev/null || true
