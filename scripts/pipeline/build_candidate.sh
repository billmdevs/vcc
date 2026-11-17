#!/usr/bin/env bash
# VERSIONED COPY (10-22 checkpoint final-dh-lg-20261022) of ~/vcc-data/campaign/20261022/build_candidate.sh, the exact
# script that built f22b (entry Yjp6E2FQY60W4HQJLgoh): build_candidate.sh final_dh_lg <run_dir> call_priority.
# Rebuild a D/E/F final candidate that differs from f22a in the DE head only (10-22).
#   build_candidate.sh <recipe> <run_dir> [priority_subdir: call_priority (joint z, shipped) | dc2/priority (DM4o)]
# 1. final_pipeline through the effects (--skip-build), reusing f22a's trained entry models (pooled channel unchanged;
#    bulk/<ctx>.npz is checked byte-identical to f22a's below);
# 2. build_streaming from f22a's calibrated alphas, one automatic correction (as f22a's recal);
# 3. vcc prep (contexts D,E,F).  Nothing is submitted here.
set -euo pipefail
RECIPE=$1
RUN=$2
PRIO=${3:-call_priority}
REPO="/home/billmdevs/devs/opus-dei/R&D/ai4science/vicells/vcc"
F22A=/home/billmdevs/vcc-data/campaign/20261022/final_nblib_dc2
export VCC_CHALLENGE_DIR=/home/billmdevs/vcc-data/challenge2026_final
cd "$REPO"
PY=.venv/bin/python
echo "[$(date -u +%H:%M:%S)] pipeline $RECIPE -> $RUN"
if [ ! -f "$RUN/bulk/D.npz" ] || [ ! -f "$RUN/bulk/E.npz" ] || [ ! -f "$RUN/bulk/F.npz" ] || [ ! -f "$RUN/dc2/cell/F.npz" ]; then
  $PY scripts/pipeline/final_pipeline.py --run-dir "$RUN" --recipe "$RECIPE" \
      --entry-model-dir "$F22A/entry_model" --entry-model-end-dir "$F22A/entry_model_end" --skip-build
fi
for c in D E F; do
    a=$(sha256sum "$RUN/bulk/$c.npz" | cut -d' ' -f1); b=$(sha256sum "$F22A/bulk/$c.npz" | cut -d' ' -f1)
    if [ "$a" != "$b" ]; then echo "POOLED CHANNEL DIFFERS from f22a for $c"; exit 3; fi
done
echo "[$(date -u +%H:%M:%S)] pooled channel byte-identical to f22a (D, E, F)"
CELL="$RUN/dc2/cell"
$PY scripts/pipeline/build_streaming.py "$RUN/prediction.h5ad" --cell-dir "$CELL" --bulk-dir "$RUN/bulk" \
    --alpha D:1.5479,E:1.6908,F:1.7048 --target 1.0 --tolerance 0.008 --carrier-spread 0.3 --base nb_lib \
    --calls 4000 --call-priority-dir "$RUN/$PRIO" --call-cpm-alpha 0.35 --contexts DEF
$PY -c "import sys; from vcc26 import challenge; open(sys.argv[1], 'w').write('\n'.join(map(str, challenge.axis())) + '\n')" "$RUN/genes_headerless.csv"
cmp "$RUN/genes_headerless.csv" "$F22A/genes_headerless.csv" && echo "gene list identical to f22a's"
vcc prep "$RUN/prediction.h5ad" -g "$RUN/genes_headerless.csv" --perts "$VCC_CHALLENGE_DIR/pert_counts.csv" \
    --contexts D,E,F -o "$RUN/submission.vcc"
sha256sum "$RUN/submission.vcc"
echo "[$(date -u +%H:%M:%S)] DONE"
