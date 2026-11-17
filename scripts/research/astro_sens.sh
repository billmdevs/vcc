#!/usr/bin/env bash
# Control-split sensitivity for the pooled astrocyte view (pre-registered JOURNAL 2026-11-01 06:40,
# BEFORE any arm score was inspected).
#
# Generation seeds 0/1/2 vary only the emission RNG; they say nothing about the control partition.
# This runs two ADDITIONAL well-stratified control partitions, each keeping every well's
# visible/reference counts identical to the crc32 split and only moving which control cells hold
# which role. Because the predictor's VISIBLE controls change, the whole prediction pipeline is rerun
# for both arms on each partition. Visible and reference stay disjoint by construction, so
# predictor/scorer control separation is preserved. Both arms get the IDENTICAL partition.
#
#   astro_sens.sh [wait_pid]   -- waits on that PID (never a pgrep loop) before starting
set -uo pipefail
REPO="/home/billmdevs/devs/opus-dei/R&D/ai4science/vicells/vcc"
B=$HOME/vcc-data/campaign/20261101/prodpath_astro
P=$HOME/vcc-data/campaign/20261031/prodpath
cd "$REPO"; PY=.venv/bin/python
ts() { date -u +%FT%TZ; }

WAIT_PID=${1:-}
if [ -n "$WAIT_PID" ]; then
  echo "[$(ts)] waiting for pid $WAIT_PID (the main three-view driver) to finish"
  while kill -0 "$WAIT_PID" 2>/dev/null; do sleep 60; done
  echo "[$(ts)] pid $WAIT_PID has exited; starting control-split sensitivity"
fi

run_partition() {         # $1 = tag, $2 = split spec
  local TAG=$1 SPEC=$2
  local OUT=$B/$TAG FX=$B/$TAG/pp
  echo "[$(ts)] ===== partition $TAG ($SPEC) ====="
  $PY scripts/eval/build_astro_fixture.py both "$OUT" "$SPEC" > "$B/${TAG}_build.log" 2>&1 \
    || { echo "[$(ts)] FIXTURE FAILED $TAG"; return 1; }
  $PY -I "$P/bundle_from_fixture.py" "$OUT/fixture" E "$FX" >> "$B/${TAG}_build.log" 2>&1 \
    || { echo "[$(ts)] BUNDLE FAILED $TAG"; return 1; }
  echo 2.0008 > "$FX/alpha_start"
  mkdir -p "$FX/runs" "$FX/logs"
  export VCC_CHALLENGE_DIR=$FX/bundle
  local ALPHA0; ALPHA0=$(cat "$FX/alpha_start")

  for A in A0 A1; do
    local RUN=$FX/runs/$A PLAN EM=()
    mkdir -p "$RUN"
    if [ "$A" = A0 ]; then PLAN="E:epithelial:0.4"; else PLAN="E:none:0"; fi
    [ "$A" = A1 ] && EM=(--entry-model-dir "$FX/runs/A0/entry_model" \
                         --entry-model-end-dir "$FX/runs/A0/entry_model_end")
    echo "[$(ts)] $TAG $A pipeline ($PLAN)"
    $PY scripts/pipeline/final_pipeline.py --run-dir "$RUN" --recipe final_dh_lg_vm --skip-build \
        "${EM[@]}" --sr-plan "$PLAN" > "$FX/logs/pipeline_$A.log" 2>&1 \
      || { echo "[$(ts)] PIPELINE FAILED $TAG $A"; return 1; }
  done

  $PY scripts/eval/astro_gate.py "$FX" > "$FX/logs/gate.txt" 2>&1
  echo "[$(ts)] $TAG gate: $(tail -1 "$FX/logs/gate.txt" | head -c 120)"

  # seed 0 only: the generation-seed spread is already measured on the crc32 partition
  for A in A0 A1; do
    local R=$FX/runs/${A}_s0
    mkdir -p "$R"
    $PY scripts/pipeline/build_streaming.py "$R/prediction.h5ad" \
        --cell-dir "$FX/runs/$A/dc2/cell" --bulk-dir "$FX/runs/$A/bulk" \
        --alpha "E:$ALPHA0" --target 1.0 --tolerance 0.008 --carrier-spread 0.3 --base bootstrap \
        --calls 4000 --call-priority-dir "$FX/runs/$A/call_priority" --call-cpm-alpha 0.35 \
        --contexts E --carriers 16 --seed 0 --require-tolerance --max-rounds 4 \
        > "$FX/logs/build_${A}_s0.log" 2>&1 \
      || { echo "[$(ts)] BUILD FAILED $TAG $A s0"; continue; }
    flock "$FX/score.lock" $PY -I "$P/score_pred.py" "$R/prediction.h5ad" "$FX/fixture" \
        "$FX/scorer" "$R/scorework" "$FX/runs/${A}_s0.score.json" \
        > "$FX/logs/score_${A}_s0.log" 2>&1 \
      || { echo "[$(ts)] SCORE FAILED $TAG $A s0"; continue; }
    rm -f -- "${R:?}/prediction.h5ad"
    echo "[$(ts)] DONE $TAG $A s0 $(grep -o '"raw": {[^}]*}' "$FX/runs/${A}_s0.score.json")"
  done
}

run_partition both_s1 seed:2026001
run_partition both_s2 seed:2026002
echo "[$(ts)] CONTROL-SPLIT SENSITIVITY COMPLETE"
