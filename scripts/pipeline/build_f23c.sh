#!/usr/bin/env bash
# f23c candidates (10-31; Bill: stage, never submit from here). f23a (`final_dh_lg_vm`, counted entry
# dQwyCmGvietAwU0CXVid) with the generator switched to bootstrap; everything else f23a's unless a knob says otherwise.
#   EF=keep    Candidate A: f23a's DE heads, call selection, joint-z priorities, VM1, DC2 sizes, D blood generic 0.4,
#              E/F epithelial 0.4, and f23a's pooled inputs -- all read from f23a's own run directory, byte for byte.
#   EF=f_none  F-only candidate: shared response D:families=K562+TCELL+JURKAT:0.4, E:epithelial:0.4, F:none:0, then
#              DC2 final sizes and the joint-z priority recomputed; D and E are checked identical to f23a's.
#   PRIO_D=jz  (default) joint-z call order for D as f23a; `dc2` (= rejected P4) is refused unless ALLOW_P4=1.
#   BASE=bootstrap (default) | nb_lib.
# Checks (each fatal): fresh output directories; f23a inputs are the files its build record names (sha256) and are
# unchanged afterwards; every context ends with |B/claim - 1| <= 0.005 (up to 6 calibration rounds); prediction gene
# axis = challenge axis = f23a's gene list; no emitted cell equals a released control, byte- or CPM-level, over all
# 360,000 cells; vcc prep + validate_vcc + package metadata; emitted-calls gate on 40 targets per context. Writes
# <run>/candidate_manifest.json (configuration, script and input hashes, calibration vs f23a, checks).
#   EF=keep build_f23c.sh <run_dir> <stage_dir>
set -euo pipefail
RUN=$1
STAGE=$2
PRIO_D=${PRIO_D:-jz}; BASE=${BASE:-bootstrap}; EF=${EF:-keep}
TOL=0.005; ROUNDS=6
REPO="/home/billmdevs/devs/opus-dei/R&D/ai4science/vicells/vcc"
F23A=/home/billmdevs/vcc-data/campaign/20261023/final_dh_lg_vm
F23A_SUB=/home/billmdevs/vcc-data/submissions/20261023_claude_final_dh_lg_vm
VPY=/home/billmdevs/.local/share/uv/tools/vcc-cli/bin/python3
export VCC_CHALLENGE_DIR=/home/billmdevs/vcc-data/challenge2026_final
cd "$REPO"
PY=.venv/bin/python
ts() { date -u +%H:%M:%S; }
die() { echo "[$(ts)] FATAL: $*" | tee -a "$RUN/build.log" >&2; exit 1; }

case "$EF" in keep|f_none) ;; *) echo "EF must be keep or f_none (the combined E/F removal is not built)"; exit 2;; esac
case "$BASE" in bootstrap|nb_lib) ;; *) echo "BASE must be bootstrap or nb_lib"; exit 2;; esac
case "$PRIO_D" in jz) ;; dc2) [ "${ALLOW_P4:-0}" = 1 ] || { echo "PRIO_D=dc2 is the rejected P4; set ALLOW_P4=1 to force"; exit 2; };; *) exit 2;; esac
for d in "$RUN" "$STAGE"; do
    if [ -e "$d" ] && [ -n "$(ls -A "$d" 2>/dev/null)" ]; then echo "$d exists and is not empty: use a fresh directory"; exit 2; fi
done
mkdir -p "$RUN" "$STAGE"
echo "[$(ts)] f23c: EF=$EF BASE=$BASE PRIO_D=$PRIO_D tol=$TOL rounds<=$ROUNDS -> $RUN (stage $STAGE)" | tee "$RUN/build.log"

# f23a's inputs: hashed now and again at the end; the build-record ones must match what f23a was built from
F23A_FILES=()
for c in D E F; do F23A_FILES+=("$F23A/cell/$c.npz" "$F23A/shr/cell/$c.npz" "$F23A/dc2/cell/$c.npz" "$F23A/dc2/priority/$c.npz" "$F23A/call_priority/$c.npz" "$F23A/bulk/$c.npz"); done
F23A_FILES+=("$F23A/genes_headerless.csv" "$F23A_SUB/submission.vcc" "$F23A_SUB/prediction.build.json")
sha256sum "${F23A_FILES[@]}" > "$RUN/f23a_inputs_before.sha256"
$PY - "$F23A_SUB/prediction.build.json" "$RUN/f23a_inputs_before.sha256" <<'PY' || die "f23a inputs differ from f23a's build record"
import json, sys
rec = json.load(open(sys.argv[1]))
have = {l.split()[1]: l.split()[0] for l in open(sys.argv[2])}
for ctx, files in rec['inputs'].items():
    for kind, ident in files.items():
        if have.get(ident['path']) != ident['sha256']:
            raise SystemExit(f'{ctx} {kind}: {ident["path"]} is not the file f23a was built from')
print('f23a inputs = the files its build record names (cell, bulk; D/E/F)')
PY

if [ "$EF" = keep ]; then
    CELL=$F23A/dc2/cell; JZ=$F23A/call_priority; DC2P=$F23A/dc2/priority
else
    echo "[$(ts)] F-only DE head: shared response, DC2 final sizes, joint-z priority" | tee -a "$RUN/build.log"
    $PY scripts/pipeline/build_shared_response_head.py --base-cell "$F23A/cell" --out "$RUN/shr" \
        --plan D:families=K562+TCELL+JURKAT:0.4,E:epithelial:0.4,F:none:0 2>&1 | tee -a "$RUN/build.log"
    $PY scripts/pipeline/dc2_production_confidence.py final-sizes --run-dir "$RUN" --pre-cell-dir "$F23A/cell" \
        --cell-dir "$RUN/shr/cell" --kappa 1.15 --ctx D,E,F 2>&1 | tee -a "$RUN/build.log"
    $PY scripts/pipeline/abc_call_consensus.py --joint-z --cell-dir "$RUN/dc2/cell" --out-dir "$RUN/call_priority" 2>&1 | tee -a "$RUN/build.log"
    $PY - "$RUN" "$F23A" <<'PY' || die "D or E differs from f23a in the F-only head"
import sys
from pathlib import Path
import numpy as np
run, f23a = Path(sys.argv[1]), Path(sys.argv[2])
for sub in ('shr/cell', 'dc2/cell', 'dc2/priority', 'call_priority'):
    for c in 'DE':
        a, b = np.load(run / sub / f'{c}.npz'), np.load(f23a / sub / f'{c}.npz')
        bad = [k for k in b.files if k not in a.files or not np.array_equal(a[k], b[k])]
        if bad:
            raise SystemExit(f'{sub}/{c}: differs from f23a in {bad}')
    a, b = np.load(run / 'dc2/cell/F.npz'), np.load(f23a / 'dc2/cell/F.npz')
    print(sub, 'D, E identical to f23a; F changed entries (dc2 lfc):', int((a['lfc'] != b['lfc']).sum()) if sub == 'dc2/cell' else '')
PY
    CELL=$RUN/dc2/cell; JZ=$RUN/call_priority; DC2P=$RUN/dc2/priority
fi
mkdir -p "$RUN/priority"
if [ "$PRIO_D" = dc2 ]; then cp "$DC2P/D.npz" "$RUN/priority/D.npz"; else cp "$JZ/D.npz" "$RUN/priority/D.npz"; fi
cp "$JZ/E.npz" "$JZ/F.npz" "$RUN/priority/"

echo "[$(ts)] emission (start alphas = f23a's)" | tee -a "$RUN/build.log"
$PY scripts/pipeline/build_streaming.py "$RUN/prediction.h5ad" --cell-dir "$CELL" --bulk-dir "$F23A/bulk" \
    --alpha D:1.5479,E:1.6908,F:1.7048 --target 1.0 --tolerance $TOL --max-rounds $ROUNDS --require-tolerance \
    --carrier-spread 0.3 --base "$BASE" --calls 4000 --call-priority-dir "$RUN/priority" --call-cpm-alpha 0.35 \
    --contexts DEF 2>&1 | tee -a "$RUN/build.log"
[ -f "$RUN/prediction.build.json" ] || die "no build record"

echo "[$(ts)] gene axis" | tee -a "$RUN/build.log"
$PY -c "import sys; from vcc26 import challenge; open(sys.argv[1], 'w').write('\n'.join(map(str, challenge.axis())) + '\n')" \
    "$RUN/genes_headerless.csv"
cmp -s "$RUN/genes_headerless.csv" "$F23A/genes_headerless.csv" || die "challenge gene axis differs from f23a's gene list"
$PY - "$RUN/prediction.h5ad" "$RUN/genes_headerless.csv" <<'PY' || die "prediction gene axis differs from the challenge axis"
import sys
import anndata as ad
a = ad.read_h5ad(sys.argv[1], backed='r')
genes = [l.rstrip('\n') for l in open(sys.argv[2])]
if list(a.var_names.astype(str)) != genes:
    raise SystemExit('prediction var_names != challenge axis')
print('prediction gene axis = challenge axis = f23a gene list,', len(genes), 'genes;', a.n_obs, 'cells')
PY

if [ "$BASE" = bootstrap ]; then
    echo "[$(ts)] control-copy check (byte and CPM level, all cells)" | tee -a "$RUN/build.log"
    $PY scripts/pipeline/check_no_control_copies.py "$RUN/prediction.h5ad" --contexts D,E,F --strict \
        --out "$RUN/copy_check.json" 2>&1 | tee -a "$RUN/build.log" || die "control-copy check failed"
fi

echo "[$(ts)] emitted-calls gate (40 targets per context)" | tee -a "$RUN/build.log"
for c in D E F; do
    $PY scripts/pipeline/emitted_calls.py "$RUN/prediction.h5ad" --context $c --targets 40 > "$RUN/gate_$c.txt" 2>&1 || die "gate failed for $c"
    tail -3 "$RUN/gate_$c.txt" | tee -a "$RUN/build.log"
done

echo "[$(ts)] package" | tee -a "$RUN/build.log"
vcc prep "$RUN/prediction.h5ad" -g "$RUN/genes_headerless.csv" --perts "$VCC_CHALLENGE_DIR/pert_counts.csv" \
    --contexts D,E,F -o "$STAGE/submission.vcc" 2>&1 | tee -a "$RUN/build.log"
"$VPY" - "$STAGE/submission.vcc" <<'PY' 2>&1 | tee "$STAGE/package_check.json" || die "package validation failed"
import json, sys, tarfile
from vcc.vccfile import META_MEMBER, validate_vcc
validate_vcc(sys.argv[1])
with tarfile.open(sys.argv[1]) as t:
    names = t.getnames()
    meta = json.loads(t.extractfile(META_MEMBER).read()) if META_MEMBER in names else None
if meta is None:
    raise SystemExit(f'no {META_MEMBER} in the package (members {names})')
ctx = meta.get('contexts')
if sorted(ctx or []) != ['D', 'E', 'F']:
    raise SystemExit(f'package contexts {ctx} are not D, E, F')
with tarfile.open('/home/billmdevs/vcc-data/submissions/20261023_claude_final_dh_lg_vm/submission.vcc') as t:
    ref = json.loads(t.extractfile(META_MEMBER).read())
diff = {k: (meta.get(k), ref.get(k)) for k in ('cli_version', 'contexts', 'n_obs', 'n_vars', 'panel_id', 'perts_fingerprint', 'schema')
        if meta.get(k) != ref.get(k)}
if diff:
    raise SystemExit(f'package metadata differs from f23a: {diff}')
print(json.dumps({'validate_vcc': 'ok', 'members': names, 'meta': meta, 'meta_equals_f23a_except_nnz': True}, indent=1, default=str))
PY
grep -q '"validate_vcc": "ok"' "$STAGE/package_check.json" || die "validate_vcc did not report ok"

sha256sum "${F23A_FILES[@]}" > "$RUN/f23a_inputs_after.sha256"
cmp -s "$RUN/f23a_inputs_before.sha256" "$RUN/f23a_inputs_after.sha256" || die "an f23a file changed during the build"
(cd "$STAGE" && sha256sum submission.vcc > sha256.txt)
cp "$RUN/prediction.build.json" "$STAGE/"
echo "Staged by scripts/pipeline/build_f23c.sh (EF=$EF BASE=$BASE PRIO_D=$PRIO_D). Do not submit without Bill's explicit approval." > "$STAGE/DO_NOT_SUBMIT"

$PY - "$RUN" "$STAGE" "$F23A_SUB/prediction.build.json" "$EF" "$BASE" "$PRIO_D" "$TOL" "$ROUNDS" <<'PY' | tee -a "$RUN/build.log"
import hashlib, json, subprocess, sys
from pathlib import Path
run, stage, f23a_rec, ef, base, prio, tol, rounds = sys.argv[1:9]
run, stage = Path(run), Path(stage)
repo = Path('.')

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 24), b''):
            h.update(b)
    return h.hexdigest()
scripts = ['scripts/pipeline/build_f23c.sh', 'scripts/pipeline/build_streaming.py', 'scripts/pipeline/build_from_effects.py', 'scripts/pipeline/build_s10_streaming.py',
           'src/vcc26/emit.py', 'src/vcc26/challenge.py', 'scripts/pipeline/check_no_control_copies.py', 'scripts/pipeline/emitted_calls.py',
           'scripts/pipeline/build_shared_response_head.py', 'scripts/pipeline/dc2_production_confidence.py', 'scripts/pipeline/abc_call_consensus.py']
git = subprocess.run(['git', 'rev-parse', 'HEAD'], capture_output=True, text=True).stdout.strip()
dirty = subprocess.run(['git', 'status', '--porcelain', '--'] + scripts, capture_output=True, text=True).stdout.split('\n')
build = json.loads((run / 'prediction.build.json').read_text())
ref = json.loads(Path(f23a_rec).read_text())
cal = {c: {'f23a_alpha': ref['contexts'][c]['alpha'], 'f23a_B_over_claim': ref['contexts'][c]['rounds'][-1]['B_over_claim'],
           'alpha': build['contexts'][c]['alpha'], 'B_over_claim': build['contexts'][c]['rounds'][-1]['B_over_claim'],
           'rounds': len(build['contexts'][c]['rounds'])} for c in build['contexts']}
man = {'candidate': {'EF': ef, 'BASE': base, 'PRIO_D': prio, 'tolerance': float(tol), 'max_rounds': int(rounds)},
       'git_head': git, 'uncommitted_scripts': [l for l in dirty if l.strip()],
       'scripts_sha256': {s: sha(s) for s in scripts},
       'emitter': build['emitter'], 'inputs': build['inputs'], 'calibration_vs_f23a': cal,
       'outputs': {'prediction_h5ad': {'path': str(run / 'prediction.h5ad'), 'sha256': sha(run / 'prediction.h5ad')},
                   'submission_vcc': {'path': str(stage / 'submission.vcc'), 'sha256': sha(stage / 'submission.vcc'),
                                      'bytes': (stage / 'submission.vcc').stat().st_size}},
       'checks': {'copy_check': json.loads((run / 'copy_check.json').read_text()) if (run / 'copy_check.json').exists() else None,
                  'gates': {c: (run / f'gate_{c}.txt').read_text().strip().splitlines()[-1] for c in 'DEF'},
                  'validate': build.get('validate'), 'f23a_inputs_unchanged': True}}
(run / 'candidate_manifest.json').write_text(json.dumps(man, indent=1))
(stage / 'candidate_manifest.json').write_text(json.dumps(man, indent=1))
print(json.dumps({'calibration_vs_f23a': cal, 'package_sha256': man['outputs']['submission_vcc']['sha256']}, indent=1))
PY
echo "[$(ts)] DONE -- staged, NOT submitted" | tee -a "$RUN/build.log"
