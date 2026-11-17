#!/usr/bin/env bash
# Submit with a receipt we can still read if the client goes quiet.
#
# 11-01: f23cf was submitted with `vcc submit --json --wait`. --json prints only on a terminal state, so when the
# server stayed non-terminal for hours the entry id never left the client's memory: `vcc status` needs an ENTRY_ID,
# the CLI has no list command, a bare `vcc cancel` resolves its target from the same local record the client had
# already cleared, and the Member Area shows no per-submission view. There was no way to ask about our own
# submission. This wrapper removes that failure mode.
#
# The id is knowable early: the CLI POSTs /api/cli/submissions BEFORE transferring, and records the new entry under
# profiles.<profile>.pending_uploads in ~/.config/vcc/state.json at that moment, clearing it once the upload
# completes. So we poll that file during the upload, persist the id the second it appears, and hand it to a separate
# `vcc status --wait` monitor. Submit never runs with --wait here: the receipt is the wrapper's job.
#
#   vcc_submit_tracked.sh <package.vcc> <model-name> <expected-sha256> [profile]
#
# Leaves behind, next to the package: submit_<model>.log, entry_<model>.txt, monitor_<model>.log.
# Exits as soon as the id is captured; the monitor keeps running in the background.
set -uo pipefail

PKG=${1:?package .vcc}
MODEL=${2:?model name}
EXPECT=${3:?expected sha256 (refuse to upload anything else)}
PROFILE=${4:-default}

STATE=$HOME/.config/vcc/state.json
LOCK=$HOME/.config/vcc/locks/submit-$PROFILE.lock
DIR=$(cd "$(dirname "$PKG")" && pwd)
SUBMIT_LOG=$DIR/submit_$MODEL.log
ENTRY_FILE=$DIR/entry_$MODEL.txt
MON_LOG=$DIR/monitor_$MODEL.log
ID_DEADLINE=${ID_DEADLINE:-900}      # seconds to wait for the id to appear
POLL=${POLL:-2}

die() { echo "ABORT: $*" >&2; exit 1; }

[ -f "$PKG" ] || die "no such package: $PKG"

# 1. Never upload an unverified file. The hash is checked before anything touches the network.
echo "verifying $PKG"
GOT=$(sha256sum "$PKG" | awk '{print $1}')
[ "$GOT" = "$EXPECT" ] || die "sha256 mismatch: expected $EXPECT, got $GOT"
echo "sha256 ok: $GOT ($(stat -c %s "$PKG") bytes)"

# 2. Refuse to start a second submission while one is genuinely live (the team allows one in progress).
if [ -f "$LOCK" ]; then
  LPID=$(python3 -c "import json,sys;print(json.load(open(sys.argv[1])).get('pid',''))" "$LOCK" 2>/dev/null || echo '')
  if [ -n "$LPID" ] && kill -0 "$LPID" 2>/dev/null; then
    die "a vcc submit is already running (pid $LPID, $LOCK). Check it before starting another."
  fi
  echo "note: stale submit lock from pid ${LPID:-?} (not running); the CLI will clear it"
fi

read_pending() {
  python3 - "$STATE" "$PROFILE" <<'PY' 2>/dev/null
import json, sys
try:
    d = json.load(open(sys.argv[1]))
except Exception:
    sys.exit(0)
p = d.get('profiles', {}).get(sys.argv[2], {}).get('pending_uploads', {}) or {}
print('\n'.join(sorted(p)))
PY
}

# 3. Start the upload WITHOUT --wait, so the client prints its receipt as soon as the entry is launched.
echo "START $(date -u +%FT%TZ)" > "$SUBMIT_LOG"
vcc submit "$PKG" -m "$MODEL" --profile "$PROFILE" --json >> "$SUBMIT_LOG" 2>&1 &
SUBMIT_PID=$!
echo "submit pid $SUBMIT_PID -> $SUBMIT_LOG"

# 4. Capture the entry id the moment the server hands one out. Deadline-bounded, and waits on the PID we started
#    (never `pgrep -f`, which matches this script's own cmdline and would hang forever).
ID=''
START=$(date +%s)
while :; do
  ID=$(read_pending | head -1)
  [ -n "$ID" ] && break
  if ! kill -0 "$SUBMIT_PID" 2>/dev/null; then
    # Client finished (or failed) before we sampled the file: take the id from its own JSON.
    ID=$(python3 - "$SUBMIT_LOG" <<'PY' 2>/dev/null
import json, re, sys
t = open(sys.argv[1], errors='replace').read()
for m in re.finditer(r'\{.*\}', t, re.S):
    try:
        v = json.loads(m.group(0)).get('entry_id')
    except Exception:
        continue
    if v:
        print(v)
        break
PY
)
    break
  fi
  [ $(( $(date +%s) - START )) -ge "$ID_DEADLINE" ] && break
  sleep "$POLL"
done

if [ -z "$ID" ]; then
  echo "WARNING: no entry id after ${ID_DEADLINE}s. The upload may still be running (pid $SUBMIT_PID)." >&2
  echo "Watch $SUBMIT_LOG; if it ends without an id, ask the organizers rather than resubmitting blindly." >&2
  exit 2
fi

printf '%s\n' "$ID" > "$ENTRY_FILE"
echo "ENTRY $ID  ($ENTRY_FILE)"

# 5. Monitor the entry in its own process, so a silent or killed submit client no longer loses the receipt.
setsid vcc status "$ID" --wait --poll-interval 30 --profile "$PROFILE" --json >> "$MON_LOG" 2>&1 &
echo "monitor pid $! -> $MON_LOG"
echo
echo "entry id:  $ID"
echo "check any time:  vcc status $ID"
exit 0
