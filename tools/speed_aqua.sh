#!/bin/bash
# Batch 40, run on the Mac (VPN on): the sketch-speed timings on Aqua, kept apart from the other Aqua work.
# Uses the committed branch origin/sketch-speed, whatever branch the Mac checkout is on. One password prompt per call.
#   bash speed_aqua.sh push [--submit]   copy the code to ~/lexichash_speed, download Mash 2.3 and minimap2 2.31 (official Linux
#                                        binaries) on the Mac and set them up in ~/lh_speed_tools, then show (or with --submit,
#                                        really submit) the jobs
#   bash speed_aqua.sh submit            submit (skips parts that are done or still queued)
#   bash speed_aqua.sh status            your jobs and the result files so far
#   bash speed_aqua.sh pull              copy ~/lh_speed_results to the Mac as lh_speed_results_<date>.tar.gz in the repository folder
# Get this script without changing branch:
#   git -C ~/lexichash fetch origin +sketch-speed:refs/remotes/origin/sketch-speed && git -C ~/lexichash show origin/sketch-speed:tools/speed_aqua.sh > /tmp/speed_aqua.sh
set -euo pipefail
AQUA_USER="${AQUA_USER:-be22b004}"; AQUA_HOST="${AQUA_HOST:-aqua.iitm.ac.in}"; AQUA_PORT="${AQUA_PORT:-40826}"
REPO="${REPO:-$HOME/lexichash}"; CACHE="${CACHE:-$HOME/lh_speed_cache}"
MASH_URL=https://github.com/marbl/Mash/releases/download/v2.3/mash-Linux64-v2.3.tar
MM2_URL=https://github.com/lh3/minimap2/releases/download/v2.31/minimap2-2.31_x64-linux.tar.bz2
CMD="${1:-}"; shift || true; SUBMIT=0
while [ $# -gt 0 ]; do case "$1" in --submit) SUBMIT=1; shift ;; *) echo "unknown argument: $1" >&2; exit 2 ;; esac; done
case "$CMD" in push|submit|status|pull) ;; *) sed -n '2,11p' "$0"; exit 2 ;; esac

DEST="$AQUA_USER@$AQUA_HOST"
CM="$HOME/.ssh/cm-lhspeed-%r@%h:%p"; mkdir -p "$HOME/.ssh"
SSH=(ssh -p "$AQUA_PORT" -o ControlMaster=auto -o ControlPath="$CM" -o ControlPersist=10m -o ConnectTimeout=15)
SCP=(scp -q -P "$AQUA_PORT" -o ControlPath="$CM")
if ! nc -z -G 8 "$AQUA_HOST" "$AQUA_PORT" >/dev/null 2>&1 && ! nc -z -w 8 "$AQUA_HOST" "$AQUA_PORT" >/dev/null 2>&1; then
  echo "Cannot reach $AQUA_HOST:$AQUA_PORT. Is the FortiClient VPN connected?" >&2; exit 1
fi

if [ "$CMD" = push ]; then   # everything that needs the network happens on the Mac, before connecting
  git -C "$REPO" fetch -q origin +sketch-speed:refs/remotes/origin/sketch-speed
  COMMIT="$(git -C "$REPO" rev-parse origin/sketch-speed)"
  CODE="$(mktemp -d)/lh_speed_code.tar.gz"
  git -C "$REPO" archive --format=tar.gz -o "$CODE" origin/sketch-speed hpc mycode/lexic_hash.cpp tests/test_sketch_impl.cpp \
    evaluation/time_sketch_impls.py evaluation/bench_sketch_scaling.cpp evaluation/summarize_batch39.py
  mkdir -p "$CACHE"
  for u in "$MASH_URL" "$MM2_URL"; do
    f="$CACHE/$(basename "$u")"; [ -s "$f" ] || curl -fsSL -o "$f" "$u"
  done
  echo "code: origin/sketch-speed $COMMIT"
fi

"${SSH[@]}" -fN "$DEST"                  # one connection, password asked once
trap '"${SSH[@]}" -O exit "$DEST" >/dev/null 2>&1 || true' EXIT

case "$CMD" in
  push)
    "${SSH[@]}" "$DEST" "mkdir -p ~/lexichash_speed"
    "${SCP[@]}" "$CODE" "$CACHE/mash-Linux64-v2.3.tar" "$CACHE/minimap2-2.31_x64-linux.tar.bz2" "$DEST:"
    "${SSH[@]}" "$DEST" "cd ~/lexichash_speed && tar xzf ~/lh_speed_code.tar.gz && echo $COMMIT > COMMIT && bash hpc/setup_speed_tools.sh ~"
    if [ "$SUBMIT" = 1 ]; then "${SSH[@]}" "$DEST" "bash -lc 'cd ~/lexichash_speed && bash hpc/submit_speed.sh'"
    else "${SSH[@]}" "$DEST" "bash -lc 'cd ~/lexichash_speed && DRY_RUN=1 bash hpc/submit_speed.sh'"
         echo "Dry run only. To submit: bash $0 submit"; fi ;;
  submit) "${SSH[@]}" "$DEST" "bash -lc 'cd ~/lexichash_speed && bash hpc/submit_speed.sh'" ;;
  status)
    "${SSH[@]}" "$DEST" "bash -lc 'qstat -u $AQUA_USER' | awk '\$4 ~ /^speed_/ {print \$4, (\$10==\"R\"?\"running\":(\$10==\"Q\"?\"waiting\":\$10))}'; \
      echo 'results:'; ls -l ~/lh_speed_results 2>/dev/null | tail -n +2 | awk '{print \"  \" \$5, \$9}'" ;;
  pull)
    stamp="$(date +%Y%m%d_%H%M)"
    "${SSH[@]}" "$DEST" "tar czf ~/lh_speed_results.tar.gz -C ~ lh_speed_results lh_speed_logs"
    "${SCP[@]}" "$DEST:lh_speed_results.tar.gz" "$REPO/lh_speed_results_$stamp.tar.gz"
    echo "copied: $REPO/lh_speed_results_$stamp.tar.gz" ;;
esac
