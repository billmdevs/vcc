#!/usr/bin/env bash
# Re-run the 18 astrocyte builds+scores on the pipelines the main driver already produced.
#
# Why this exists: the main driver inherited HFF's alpha_start 2.0008, which does not converge on this
# fixture. `--require-tolerance` (added 10-31 precisely so a declared tolerance is enforced) refused to
# write any of them -- "E: B/claim 0.9692 is outside 1.0 +/- 0.008 after 2 round(s); nothing more is
# written" -- so no miscalibrated arm was shipped. The fix is to let the calibration loop take the extra
# rounds it asks for (--max-rounds 4) rather than hand-setting a per-view alpha; the end state is still
# enforced, so a build that cannot reach tolerance in 4 rounds still fails loudly.
#
# Pipelines are NOT rerun: only the build+score stage depends on alpha.
#   astro_builds.sh [wait_pid]
set -uo pipefail
REPO="/home/billmdevs/devs/opus-dei/R&D/ai4science/vicells/vcc"
B=$HOME/vcc-data/campaign/20261101/prodpath_astro
P=$HOME/vcc-data/campaign/20261031/prodpath
cd "$REPO"; PY=.venv/bin/python
ts() { date -u +%FT%TZ; }

WAIT_PID=${1:-}
if [ -n "$WAIT_PID" ]; then
  echo "[$(ts)] waiting for pid $WAIT_PID (main driver) so every view has its pipelines"
  while kill -0 "$WAIT_PID" 2>/dev/null; do sleep 60; done
  echo "[$(ts)] pid $WAIT_PID exited; starting builds"
fi

for V in both w1 w2; do
  FX=$B/$V/pp
  [ -d "$FX/runs/A0/dc2/cell" ] && [ -d "$FX/runs/A1/dc2/cell" ] || {
    echo "[$(ts)] SKIP $V: pipelines incomplete (A0 or A1 has no dc2/cell)"; continue; }
  export VCC_CHALLENGE_DIR=$FX/bundle
  ALPHA0=$(cat "$FX/alpha_start")
  echo "[$(ts)] ===== view $V builds (alpha_start $ALPHA0, max-rounds 4) ====="
  $PY scripts/eval/astro_gate.py "$FX" > "$FX/logs/gate.txt" 2>&1
  echo "[$(ts)] $V gate: $(grep -E '^GATE' "$FX/logs/gate.txt" | head -1)"
  for A in A0 A1; do
    for S in 0 1 2; do
      R=$FX/runs/${A}_s$S; mkdir -p "$R"
      $PY scripts/pipeline/build_streaming.py "$R/prediction.h5ad" \
          --cell-dir "$FX/runs/$A/dc2/cell" --bulk-dir "$FX/runs/$A/bulk" \
          --alpha "E:$ALPHA0" --target 1.0 --tolerance 0.008 --carrier-spread 0.3 --base bootstrap \
          --calls 4000 --call-priority-dir "$FX/runs/$A/call_priority" --call-cpm-alpha 0.35 \
          --contexts E --carriers 16 --seed "$S" --require-tolerance --max-rounds 4 \
          > "$FX/logs/build_${A}_s$S.log" 2>&1 \
        || { echo "[$(ts)] BUILD FAILED $V $A s$S: $(tail -1 "$FX/logs/build_${A}_s$S.log" | head -c 160)"; continue; }
      flock "$FX/score.lock" $PY -I "$P/score_pred.py" "$R/prediction.h5ad" "$FX/fixture" \
          "$FX/scorer" "$R/scorework" "$FX/runs/${A}_s$S.score.json" \
          > "$FX/logs/score_${A}_s$S.log" 2>&1 \
        || { echo "[$(ts)] SCORE FAILED $V $A s$S"; continue; }
      rm -f -- "${R:?}/prediction.h5ad"
      echo "[$(ts)] DONE $V $A s$S $(grep -o '"raw": {[^}]*}' "$FX/runs/${A}_s$S.score.json")"
    done
  done
done
echo "[$(ts)] BUILDS COMPLETE"
$PY scripts/eval/astro_account.py "$B" both w1 w2 || true
