#!/usr/bin/env bash
# f23b (10-23, Bill): f23a (`final_dh_lg_vm`, entry dQwyCmGvietAwU0CXVid) with DC2 reverted to r20b's board-tested
# jz-l1opt per-cell sizes, l1opt's |c| decile edges taken over genes at control CPM >= EDGE (recipe `final_dh_lg_vm_jz`;
# JOURNAL 10-23 14:32). DH1, LG1 and VM1 as f23a.
# Reuses f23a's upstream outputs, copied into RUN beforehand (effects, pooled bulk, cell blend, joint z; checked
# byte-identical below), then recomputes the per-cell finish, the shared response, the joint-z call priority, the
# emission (f23a's calibrated alphas, one automatic correction) and the package. Nothing is submitted here.
#   build_f23b.sh <run_dir> [edge_cpm, default 0.5]
set -euo pipefail
RUN=$1
EDGE=${2:-0.5}
REPO="/home/billmdevs/devs/opus-dei/R&D/ai4science/vicells/vcc"
F23A=/home/billmdevs/vcc-data/campaign/20261023/final_dh_lg_vm
export VCC_CHALLENGE_DIR=/home/billmdevs/vcc-data/challenge2026_final
cd "$REPO"
PY=.venv/bin/python
for d in effects bulk cell_raw; do
    for c in D E F; do
        cmp -s "$RUN/$d/$c.npz" "$F23A/$d/$c.npz" || { echo "INPUT $d/$c.npz differs from f23a"; exit 3; }
    done
done
cmp -s "$RUN/joint_z/panel_zsum.npz" "$F23A/joint_z/panel_zsum.npz" || { echo "joint_z differs from f23a"; exit 3; }
echo "[$(date -u +%H:%M:%S)] inputs byte-identical to f23a (effects, bulk, cell_raw, joint_z)"
$PY scripts/pipeline/percell_finish.py "$RUN/cell_raw" "$RUN/cell" --jz-file "$RUN/joint_z/panel_zsum.npz" \
    --cpca-k 100 --cpca-retain 0.5 --cpca-fraction 0.2 --l1opt --kappa 1.15 --l1opt-edge-cpm "$EDGE"
$PY scripts/pipeline/build_shared_response_head.py --base-cell "$RUN/cell" --out "$RUN/shr" \
    --plan D:families=K562+TCELL+JURKAT:0.4,E:epithelial:0.4,F:epithelial:0.4
$PY scripts/pipeline/abc_call_consensus.py --joint-z --cell-dir "$RUN/shr/cell" --out-dir "$RUN/call_priority"
echo "[$(date -u +%H:%M:%S)] DE head done (jz-l1opt, edges CPM >= $EDGE); emission next"
$PY scripts/pipeline/build_streaming.py "$RUN/prediction.h5ad" --cell-dir "$RUN/shr/cell" --bulk-dir "$RUN/bulk" \
    --alpha D:1.5479,E:1.6908,F:1.7048 --target 1.0 --tolerance 0.008 --carrier-spread 0.3 --base nb_lib \
    --calls 4000 --call-priority-dir "$RUN/call_priority" --call-cpm-alpha 0.35 --contexts DEF
$PY -c "import sys; from vcc26 import challenge; open(sys.argv[1], 'w').write('\n'.join(map(str, challenge.axis())) + '\n')" \
    "$RUN/genes_check.csv"
cmp "$RUN/genes_check.csv" "$F23A/genes_headerless.csv" && echo "gene list identical to f23a's"
vcc prep "$RUN/prediction.h5ad" -g "$RUN/genes_headerless.csv" --perts "$VCC_CHALLENGE_DIR/pert_counts.csv" \
    --contexts D,E,F -o "$RUN/submission.vcc"
sha256sum "$RUN/submission.vcc"
echo "[$(date -u +%H:%M:%S)] DONE"
