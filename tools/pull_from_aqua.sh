#!/bin/bash
# Run on the Mac (VPN on). Packs the small result files on Aqua (hpc/collect.sh) and copies the archive here. One password prompt.
#   bash tools/pull_from_aqua.sh            job counts, then pack and copy to ~/lexichash/lh_results_<date>.tar.gz
#   bash tools/pull_from_aqua.sh --status   job counts and the names of waiting/running jobs only (nothing copied)
# Copies Aqua -> Mac only; nothing on Aqua is changed except the new archive in Aqua's home folder.
set -euo pipefail
AQUA_USER="${AQUA_USER:-be22b004}"; AQUA_HOST="${AQUA_HOST:-aqua.iitm.ac.in}"; AQUA_PORT="${AQUA_PORT:-40826}"
REPO="$(cd "$(dirname "$0")/.." && pwd)"
STATUS=0; [ "${1:-}" = "--status" ] && STATUS=1
DEST="$AQUA_USER@$AQUA_HOST"
CM="$HOME/.ssh/cm-lh-%r@%h:%p"; mkdir -p "$HOME/.ssh"
SSH=(ssh -p "$AQUA_PORT" -o ControlMaster=auto -o ControlPath="$CM" -o ControlPersist=10m -o ConnectTimeout=15)
if ! nc -z -G 8 "$AQUA_HOST" "$AQUA_PORT" >/dev/null 2>&1 && ! nc -z -w 8 "$AQUA_HOST" "$AQUA_PORT" >/dev/null 2>&1; then
  echo "Cannot reach $AQUA_HOST:$AQUA_PORT. Is the FortiClient VPN connected?" >&2; exit 1
fi
"${SSH[@]}" -fN "$DEST"
trap '"${SSH[@]}" -O exit "$DEST" >/dev/null 2>&1 || true' EXIT

echo "== your jobs on Aqua:"
"${SSH[@]}" "$DEST" "qstat -u $AQUA_USER 2>/dev/null | awk '\$2==\"$AQUA_USER\"{n[\$10]++; s[\$10]=s[\$10]\" \"\$4} END{for(k in n) printf \"  %d %s:%s\n\", n[k], (k==\"R\"?\"running\":(k==\"Q\"?\"waiting\":k)), s[k]}'" || true
[ "$STATUS" = 1 ] && exit 0

out="$("${SSH[@]}" "$DEST" "cd ~/lexichash && bash hpc/collect.sh" | tail -1)"
remote="$(echo "$out" | awk '{print $NF}')"
case "$remote" in *lh_results_*.tar.gz) ;; *) echo "collect.sh did not report an archive: $out" >&2; exit 1 ;; esac
scp -q -P "$AQUA_PORT" -o ControlPath="$CM" "$DEST:$remote" "$REPO/"
local="$REPO/$(basename "$remote")"
echo "copied: $local ($(du -h "$local" | cut -f1))"
echo "files per folder:"
tar tzf "$local" | grep -v '/$' | sed 's|^\./||' | awk -F/ '{print (NF>2 ? $1"/"$2 : $1)}' | sort | uniq -c | sed 's/^/  /'
