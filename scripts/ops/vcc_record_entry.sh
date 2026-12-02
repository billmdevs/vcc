#!/usr/bin/env bash
# Record a recovered entry id and read its status. READ-ONLY: no submit, no cancel, no upload.
#
# The f23cf failure was an entry id that existed only inside a running process. So this writes the id to
# disk FIRST and queries second -- if the query dies, the id survives. Also arms a bounded entry-level
# poller, which is what `limits` watching was only ever a stand-in for.
#
#   vcc_record_entry.sh <ENTRY_ID> [profile]
set -uo pipefail
ID=${1:?entry id}
PROFILE=${2:-default}
# VCC_SUB_DIR lets the failure path be tested without writing the real receipt file.
S=${VCC_SUB_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/data/submissions/20261031_claude_f23c_F}
mkdir -p "$S"
ENTRY_FILE=$S/entry_f23cf.txt
LOG=$S/watch_f23cf.log
ESTATE=$S/entry_f23cf.state.json
ts() { date -u +%FT%TZ; }

# Refuse obvious junk, but do not be clever about the format: ids are opaque.
case "$ID" in
  *[!A-Za-z0-9_-]*) echo "ABORT: '$ID' has characters an entry id does not use" >&2; exit 2 ;;
esac
[ ${#ID} -ge 8 ] || { echo "ABORT: '$ID' is too short to be an entry id" >&2; exit 2; }

# 1. PERSIST FIRST, always, before anything can fail.
printf '%s\n' "$ID" > "$ENTRY_FILE"
echo "$(ts) ENTRY ID RECORDED $ID -> $ENTRY_FILE" >> "$LOG"
echo "recorded $ID -> $ENTRY_FILE"

# 2. One read-only status read, captured whatever happens.
OUT=$(vcc status "$ID" --profile "$PROFILE" --json 2>&1); RC=$?
echo "$(ts) STATUS rc=$RC $OUT" >> "$LOG"
printf '%s\n' "$OUT" > "$ESTATE"
echo "exit $RC; status written to $ESTATE"
echo "$OUT" | head -c 1200; echo

if [ $RC -ne 0 ]; then
  echo "NOTE: non-zero exit means failed, or not a valid submission id for this account." >&2
  echo "      The id is still recorded; do not resubmit on the strength of this alone." >&2
fi

# 3. Arm a bounded entry-level poller. Deliberately NOT `--wait --json`: that is the exact combination
#    that printed nothing for hours and lost the receipt. Each poll is logged on its own line.
POLL=${POLL:-300}; MAX=${MAX:-240}
if [ "${NO_POLLER:-}" = 1 ]; then echo "poller suppressed (NO_POLLER=1)"; exit $RC; fi
setsid bash -c '
  ID=$1; PROFILE=$2; LOG=$3; ESTATE=$4; POLL=$5; MAX=$6; i=0
  while [ $i -lt $MAX ]; do
    O=$(vcc status "$ID" --profile "$PROFILE" --json 2>&1); R=$?
    printf "%s ENTRY-POLL %d rc=%s %s\n" "$(date -u +%FT%TZ)" "$i" "$R" "$O" >> "$LOG"
    printf "%s\n" "$O" > "$ESTATE"
    T=$(printf "%s" "$O" | python3 -c "
import json,sys
try: d=json.load(sys.stdin)
except Exception: print(\"\"); raise SystemExit
print(\"yes\" if d.get(\"is_terminal\") else \"\")" 2>/dev/null)
    if [ "$T" = yes ]; then
      printf "%s ENTRY TERMINAL -- stop polling; read %s and verify the leaderboard Latest Submission\n" "$(date -u +%FT%TZ)" "$ESTATE" >> "$LOG"
      exit 0
    fi
    i=$((i+1)); sleep "$POLL"
  done
  printf "%s ENTRY-POLL BOUND REACHED after %d polls; restart if still unresolved\n" "$(date -u +%FT%TZ)" "$MAX" >> "$LOG"
' _ "$ID" "$PROFILE" "$LOG" "$ESTATE" "$POLL" "$MAX" >/dev/null 2>&1 &
echo "entry-level poller armed (every ${POLL}s, max ${MAX} polls) -> $LOG"
