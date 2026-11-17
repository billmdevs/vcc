#!/usr/bin/env bash
# Astrocyte Context-E comparison: A0 (E:epithelial:0.4, what production carries) vs A1 (E:none:0).
# Pre-registered JOURNAL 2026-11-01 05:45, corrected 06:10 / 06:30.
#
# Per Bill (06:2x): pooled ("both") is the PRIMARY comparison and runs first; w1 and w2 are technical
# consistency checks and are NOT required to reach significance. Each arm generates its OWN post-generic
# DC2 effects and call priorities; pooled outputs are shared between arms only where a byte comparison
# shows them identical, and that comparison is recorded rather than assumed. Both arms use the same
# control partitions (baked into the fixture by crc32 parity, per well) and the same generation seeds.
set -uo pipefail
REPO="/home/billmdevs/devs/opus-dei/R&D/ai4science/vicells/vcc"
B=$HOME/vcc-data/campaign/20261101/prodpath_astro
P=$HOME/vcc-data/campaign/20261031/prodpath
cd "$REPO"; PY=.venv/bin/python
ts() { date -u +%FT%TZ; }

for V in both w1 w2; do
  FX=$B/$V/pp
  export VCC_CHALLENGE_DIR=$FX/bundle
  ALPHA0=$(cat "$FX/alpha_start")
  echo "[$(ts)] ===== view $V (alpha_start $ALPHA0) ====="

  for A in A0 A1; do
    RUN=$FX/runs/$A; mkdir -p "$RUN"
    if [ "$A" = A0 ]; then PLAN="E:epithelial:0.4"; else PLAN="E:none:0"; fi
    EM=()
    # The entry model is trained upstream of the shared-response generic, so it cannot differ by arm;
    # reusing A0's avoids retraining it. Everything downstream of the generic is rebuilt per arm.
    [ "$A" = A1 ] && EM=(--entry-model-dir "$FX/runs/A0/entry_model" \
                         --entry-model-end-dir "$FX/runs/A0/entry_model_end")
    echo "[$(ts)] $V $A pipeline ($PLAN)"
    $PY scripts/pipeline/final_pipeline.py --run-dir "$RUN" --recipe final_dh_lg_vm --skip-build \
        "${EM[@]}" --sr-plan "$PLAN" > "$FX/logs/pipeline_$A.log" 2>&1 \
      || { echo "[$(ts)] PIPELINE FAILED $V $A -- see logs/pipeline_$A.log"; continue 2; }
  done

  for D in bulk dc2/cell call_priority; do
    if diff -r "$FX/runs/A0/$D" "$FX/runs/A1/$D" > "$FX/logs/diff_$(echo "$D" | tr / _).txt" 2>&1; then
      echo "[$(ts)] $V $D IDENTICAL between arms"
    else
      echo "[$(ts)] $V $D DIFFERS between arms (expected for post-generic outputs)"
    fi
  done

  for A in A0 A1; do
    for S in 0 1 2; do
      R=$FX/runs/${A}_s$S; mkdir -p "$R"
      $PY scripts/pipeline/build_streaming.py "$R/prediction.h5ad" \
          --cell-dir "$FX/runs/$A/dc2/cell" --bulk-dir "$FX/runs/$A/bulk" \
          --alpha "E:$ALPHA0" --target 1.0 --tolerance 0.008 --carrier-spread 0.3 --base bootstrap \
          --calls 4000 --call-priority-dir "$FX/runs/$A/call_priority" --call-cpm-alpha 0.35 \
          --contexts E --carriers 16 --seed "$S" --require-tolerance \
          > "$FX/logs/build_${A}_s$S.log" 2>&1 \
        || { echo "[$(ts)] BUILD FAILED $V $A s$S"; continue; }
      flock "$FX/score.lock" $PY -I "$P/score_pred.py" "$R/prediction.h5ad" "$FX/fixture" \
          "$FX/scorer" "$R/scorework" "$FX/runs/${A}_s$S.score.json" \
          > "$FX/logs/score_${A}_s$S.log" 2>&1 \
        || { echo "[$(ts)] SCORE FAILED $V $A s$S"; continue; }
      rm -f -- "${R:?}/prediction.h5ad"
      echo "[$(ts)] DONE $V $A s$S $(grep -o '"raw": {[^}]*}' "$FX/runs/${A}_s$S.score.json")"
    done
  done
  echo "[$(ts)] ===== view $V complete ====="
done
echo "[$(ts)] ALL VIEWS COMPLETE"
