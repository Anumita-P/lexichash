#!/bin/bash
# Run on the Mac (VPN on). Copies the current code to Aqua and, if asked, runs commands there. One password prompt.
#   bash tools/push_to_aqua.sh                         copy the code only (hpc, tests, evaluation scripts, lexic_hash.cpp, README, RESOLVE_LOG)
#   bash tools/push_to_aqua.sh --data                  also copy ~/lexichash/real_reads_out (Mac -> Aqua only; never the other way)
#   bash tools/push_to_aqua.sh --run "CMD" [--run ...] then run each CMD in ~/lexichash on Aqua, as a DRY RUN (DRY_RUN=1)
#   bash tools/push_to_aqua.sh --submit --run "CMD"    the same, really submitting
#   bash tools/push_to_aqua.sh --no-code --run "CMD"   skip the code copy (just run commands)
#   bash tools/push_to_aqua.sh --copy FILE             also copy FILE into the Aqua home folder (e.g. the upstream LexicHash tarball)
# Example: bash tools/push_to_aqua.sh --run 'bash hpc/submit_batch31.sh --task e4nctc'
# The code comes from the committed state of the current branch (git archive), not from unsaved edits.
set -euo pipefail
AQUA_USER="${AQUA_USER:-be22b004}"; AQUA_HOST="${AQUA_HOST:-aqua.iitm.ac.in}"; AQUA_PORT="${AQUA_PORT:-40826}"
REPO="$(cd "$(dirname "$0")/.." && pwd)"
DATA=0; SUBMIT=0; CODE=1; RUNS=(); COPIES=()
while [ $# -gt 0 ]; do
  case "$1" in
    --data) DATA=1; shift ;;
    --submit) SUBMIT=1; shift ;;
    --no-code) CODE=0; shift ;;
    --run) RUNS+=("$2"); shift 2 ;;
    --copy) [ -f "$2" ] || { echo "no such file: $2" >&2; exit 2; }; COPIES+=("$2"); shift 2 ;;
    -h|--help) sed -n '2,10p' "$0"; exit 0 ;;
    *) echo "unknown argument: $1 (see --help)" >&2; exit 2 ;;
  esac
done
DEST="$AQUA_USER@$AQUA_HOST"
CM="$HOME/.ssh/cm-lh-%r@%h:%p"; mkdir -p "$HOME/.ssh"
SSH=(ssh -p "$AQUA_PORT" -o ControlMaster=auto -o ControlPath="$CM" -o ControlPersist=10m -o ConnectTimeout=15)

# 1. is Aqua reachable (VPN)?
if ! nc -z -G 8 "$AQUA_HOST" "$AQUA_PORT" >/dev/null 2>&1 && ! nc -z -w 8 "$AQUA_HOST" "$AQUA_PORT" >/dev/null 2>&1; then
  echo "Cannot reach $AQUA_HOST:$AQUA_PORT. Is the FortiClient VPN connected?" >&2; exit 1
fi
# 2. open one ssh connection (password asked once; later steps reuse it)
"${SSH[@]}" -fN "$DEST"
trap '"${SSH[@]}" -O exit "$DEST" >/dev/null 2>&1 || true' EXIT

# 3. code
if [ "$CODE" = 1 ]; then
  cd "$REPO"
  BR="$(git rev-parse --abbrev-ref HEAD)"; SHA="$(git rev-parse --short HEAD)"
  [ -z "$(git status --porcelain -- hpc tests evaluation mycode/lexic_hash.cpp tools | grep -v '^??' || true)" ] \
    || echo "NOTE: uncommitted changes in hpc/tests/evaluation/tools are NOT copied (only commit $SHA is)."
  TGZ="${TMPDIR:-/tmp}/lh_code_$$.tgz"
  git archive --format=tar.gz -o "$TGZ" HEAD -- hpc tests tools evaluation ':(exclude)evaluation/results' mycode/lexic_hash.cpp README.md RESOLVE_LOG.md
  echo "code: branch $BR, commit $SHA, $(du -k "$TGZ" | cut -f1) KB"
  scp -q -P "$AQUA_PORT" -o ControlPath="$CM" "$TGZ" "$DEST:lh_code.tgz"
  "${SSH[@]}" "$DEST" "cd ~/lexichash && tar xzf ~/lh_code.tgz && echo '$BR $SHA' > .lh_code_version && echo 'Aqua now has code '\$(cat .lh_code_version)"
  rm -f "$TGZ"
fi

# 3b. extra files into the Aqua home folder
for f in "${COPIES[@]+"${COPIES[@]}"}"; do
  scp -q -P "$AQUA_PORT" -o ControlPath="$CM" "$f" "$DEST:" && echo "copied $(basename "$f") to the Aqua home folder"
done

# 4. data (Mac -> Aqua only)
if [ "$DATA" = 1 ]; then
  rsync -a --partial -v -e "ssh -p $AQUA_PORT -o ControlPath=$CM" "$REPO/real_reads_out/" "$DEST:real_reads_out/"
  echo "read counts on Aqua (the two numbers must be equal):"
  "${SSH[@]}" "$DEST" 'cd ~/real_reads_out && for f in *_fwd_reads.fasta; do b=${f%_fwd_reads.fasta}; echo "  $b $(grep -c ">" ${b}_reads.fasta 2>/dev/null || echo MISSING) $(grep -c ">" $f)"; done'
fi

# 5. commands
for c in "${RUNS[@]+"${RUNS[@]}"}"; do
  if [ "$SUBMIT" = 1 ]; then pre=""; echo "== on Aqua: $c"; else pre="export DRY_RUN=1; "; echo "== on Aqua (dry run; add --submit to submit): $c"; fi
  "${SSH[@]}" "$DEST" "cd ~/lexichash && ${pre}$c" || echo "   (command ended with an error; see above)"
done
echo "== your jobs on Aqua:"; "${SSH[@]}" "$DEST" "bash -lc 'qstat -u $AQUA_USER' | awk '\$2==\"$AQUA_USER\"{print \$10}' | sort | uniq -c | sed 's/R\$/running/;s/Q\$/waiting/'" || true
