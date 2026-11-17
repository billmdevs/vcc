#!/usr/bin/env bash
# f24a (11-02, O5/O5b): f23cf (= f23c_F, the counted final entry) with ONE change -- the pooled moment's erased
# cis-neighbour entries are emitted at the H1 Flex CRISPRi spreading profile (`build_streaming.py --cis-repair`).
# Everything else is f23cf's, read from the files f23cf's build record names (sha256-verified before and after):
# DE head (f23c_F dc2/cell), call priority (f23c_F priority), pooled bulk (f23a bulk), generator bootstrap, calls
# 4000, carrier spread 0.3, B/claim target 1.0 +/- 0.005 (<= 6 rounds), start alphas = f23cf's final alphas.
# Checks (each fatal): fresh directories; f23cf inputs = its build record and unchanged afterwards; convergence;
# repair counts = the dry run (D 127 / E 120 / F 137 entries); prediction gene axis = challenge axis = f23cf's gene
# list; no emitted cell equals a released control (byte or CPM, all cells); emitted-calls gate; vcc prep +
# validate_vcc + package metadata = f23cf's except nnz; non-carrier cells identical to f23cf's on sampled targets.
#   build_f24a.sh <run_dir> <stage_dir>
set -euo pipefail
RUN=$1
STAGE=$2
TOL=0.005; ROUNDS=6
REPO="/home/billmdevs/devs/opus-dei/R&D/ai4science/vicells/vcc"
F23C=/home/billmdevs/vcc-data/campaign/20261031/f23c_F
F23C_SUB=/home/billmdevs/vcc-data/submissions/20261031_claude_f23c_F
VPY=/home/billmdevs/.local/share/uv/tools/vcc-cli/bin/python3
export VCC_CHALLENGE_DIR=/home/billmdevs/vcc-data/challenge2026_final
cd "$REPO"
PY=.venv/bin/python
ts() { date -u +%H:%M:%S; }
die() { echo "[$(ts)] FATAL: $*" | tee -a "$RUN/build.log" >&2; exit 1; }
# RESUME_FROM=compare: continue a run whose emission and earlier checks all passed (11-02 06:37Z: the first run
# stopped at a mis-specified comparison tolerance, see compare_to_incumbent.RISE_TOL); every earlier output must exist.
RESUME_FROM=${RESUME_FROM:-}
if [ -z "$RESUME_FROM" ]; then
    for d in "$RUN" "$STAGE"; do
        if [ -e "$d" ] && [ -n "$(ls -A "$d" 2>/dev/null)" ]; then echo "$d exists and is not empty: use a fresh directory"; exit 2; fi
    done
    mkdir -p "$RUN" "$STAGE"
    echo "[$(ts)] f24a = f23cf + cis repair; tol=$TOL rounds<=$ROUNDS -> $RUN (stage $STAGE)" | tee "$RUN/build.log"
else
    [ "$RESUME_FROM" = compare ] || { echo "RESUME_FROM must be compare"; exit 2; }
    for f in prediction.h5ad prediction.build.json inputs.env f23cf_inputs_before.sha256 copy_check.json gate_D.txt gate_E.txt gate_F.txt genes_headerless.csv; do
        [ -s "$RUN/$f" ] || { echo "resume: $RUN/$f is missing -- run the full build"; exit 2; }
    done
    [ -z "$(ls -A "$STAGE" 2>/dev/null)" ] || { echo "resume: stage $STAGE is not empty"; exit 2; }
    echo "[$(ts)] RESUME from the f23cf comparison (emission + earlier checks passed in this run)" | tee -a "$RUN/build.log"
fi

if [ -z "$RESUME_FROM" ]; then
# f23cf's inputs, by its own build record
$PY - "$F23C_SUB/prediction.build.json" "$RUN/inputs.env" <<'PY' || die "cannot read f23cf's build record"
import json, sys
rec = json.load(open(sys.argv[1]))
from pathlib import Path
cell = {Path(rec['inputs'][c]['cell']['path']).parent for c in 'DEF'}
bulk = {Path(rec['inputs'][c]['bulk']['path']).parent for c in 'DEF'}
prio = {Path(rec['inputs'][c]['priority']['path']).parent for c in 'DEF'}
assert len(cell) == len(bulk) == len(prio) == 1, (cell, bulk, prio)
alpha = ','.join(f"{c}:{rec['contexts'][c]['alpha']:.4f}" for c in 'DEF')
open(sys.argv[2], 'w').write(f'CELL={cell.pop()}\nBULK={bulk.pop()}\nPRIO={prio.pop()}\nALPHA={alpha}\n')
PY
fi
# shellcheck disable=SC1090
source "$RUN/inputs.env"
echo "[$(ts)] inputs: CELL=$CELL BULK=$BULK PRIO=$PRIO start alphas $ALPHA" | tee -a "$RUN/build.log"
IN_FILES=()
for c in D E F; do IN_FILES+=("$CELL/$c.npz" "$BULK/$c.npz" "$PRIO/$c.npz"); done
IN_FILES+=("$F23C/genes_headerless.csv" "$F23C_SUB/submission.vcc" "$F23C_SUB/prediction.build.json")
if [ -z "$RESUME_FROM" ]; then
sha256sum "${IN_FILES[@]}" > "$RUN/f23cf_inputs_before.sha256"
$PY - "$F23C_SUB/prediction.build.json" "$RUN/f23cf_inputs_before.sha256" <<'PY' || die "f23cf inputs differ from its build record"
import json, sys
rec = json.load(open(sys.argv[1]))
have = {l.split()[1]: l.split()[0] for l in open(sys.argv[2])}
for ctx, files in rec['inputs'].items():
    for kind, ident in files.items():
        if have.get(ident['path']) != ident['sha256']:
            raise SystemExit(f'{ctx} {kind}: {ident["path"]} is not the file f23cf was built from')
print('f23cf inputs = the files its build record names (cell, bulk, priority; D/E/F)')
PY
grep -q db9754c2ec7ebdf6b0badebdaeffa043e822b6263a59dfcb264d15511e9250b6 "$RUN/f23cf_inputs_before.sha256" \
    || die "f23cf package checksum is not the counted entry's"

echo "[$(ts)] emission with --cis-repair (start alphas = f23cf's)" | tee -a "$RUN/build.log"
$PY scripts/pipeline/build_streaming.py "$RUN/prediction.h5ad" --cell-dir "$CELL" --bulk-dir "$BULK" \
    --alpha "$ALPHA" --target 1.0 --tolerance $TOL --max-rounds $ROUNDS --require-tolerance \
    --carrier-spread 0.3 --base bootstrap --calls 4000 --call-priority-dir "$PRIO" --call-cpm-alpha 0.35 \
    --contexts DEF --cis-repair 2>&1 | tee -a "$RUN/build.log"
[ -f "$RUN/prediction.build.json" ] || die "no build record"
$PY - "$RUN/prediction.build.json" <<'PY' || die "cis repair counts differ from the dry run"
import json, sys
rec = json.load(open(sys.argv[1]))
want = {'D': 127, 'E': 120, 'F': 137}
got = {c: rec['cis_repair'][c]['entries'] for c in 'DEF'}
if got != want:
    raise SystemExit(f'repair entries {got} != dry run {want}')
print('cis repair entries = dry run:', got)
PY

echo "[$(ts)] gene axis" | tee -a "$RUN/build.log"
$PY -c "import sys; from vcc26 import challenge; open(sys.argv[1], 'w').write('\n'.join(map(str, challenge.axis())) + '\n')" \
    "$RUN/genes_headerless.csv"
cmp -s "$RUN/genes_headerless.csv" "$F23C/genes_headerless.csv" || die "challenge gene axis differs from f23cf's gene list"
$PY - "$RUN/prediction.h5ad" "$RUN/genes_headerless.csv" <<'PY' || die "prediction gene axis differs from the challenge axis"
import sys
import anndata as ad
a = ad.read_h5ad(sys.argv[1], backed='r')
genes = [l.rstrip('\n') for l in open(sys.argv[2])]
if list(a.var_names.astype(str)) != genes:
    raise SystemExit('prediction var_names != challenge axis')
print('prediction gene axis = challenge axis = f23cf gene list,', len(genes), 'genes;', a.n_obs, 'cells')
PY

echo "[$(ts)] control-copy check (byte and CPM level, all cells)" | tee -a "$RUN/build.log"
$PY scripts/pipeline/check_no_control_copies.py "$RUN/prediction.h5ad" --contexts D,E,F --strict \
    --out "$RUN/copy_check.json" 2>&1 | tee -a "$RUN/build.log" || die "control-copy check failed"

echo "[$(ts)] emitted-calls gate (40 targets per context)" | tee -a "$RUN/build.log"
for c in D E F; do
    $PY scripts/pipeline/emitted_calls.py "$RUN/prediction.h5ad" --context $c --targets 40 > "$RUN/gate_$c.txt" 2>&1 || die "gate failed for $c"
    tail -3 "$RUN/gate_$c.txt" | tee -a "$RUN/build.log"
done

fi
echo "[$(ts)] f24a vs f23cf: per-cell (non-carrier) cells identical, pooled change confined to the repaired rows" | tee -a "$RUN/build.log"
$PY scripts/pipeline/compare_to_incumbent.py "$RUN/prediction.h5ad" "$F23C/prediction.h5ad" "$RUN/prediction.build.json" \
    --out "$RUN/compare_f23cf.json" 2>&1 | tee -a "$RUN/build.log" || die "comparison with f23cf failed"

echo "[$(ts)] package" | tee -a "$RUN/build.log"
vcc prep "$RUN/prediction.h5ad" -g "$RUN/genes_headerless.csv" --perts "$VCC_CHALLENGE_DIR/pert_counts.csv" \
    --contexts D,E,F -o "$STAGE/submission.vcc" 2>&1 | tee -a "$RUN/build.log"
"$VPY" - "$STAGE/submission.vcc" "$F23C_SUB/submission.vcc" <<'PY' 2>&1 | tee "$STAGE/package_check.json" || die "package validation failed"
import json, sys, tarfile
from vcc.vccfile import META_MEMBER, validate_vcc
validate_vcc(sys.argv[1])
with tarfile.open(sys.argv[1]) as t:
    names = t.getnames()
    meta = json.loads(t.extractfile(META_MEMBER).read()) if META_MEMBER in names else None
if meta is None:
    raise SystemExit(f'no {META_MEMBER} in the package (members {names})')
if sorted(meta.get('contexts') or []) != ['D', 'E', 'F']:
    raise SystemExit(f"package contexts {meta.get('contexts')} are not D, E, F")
with tarfile.open(sys.argv[2]) as t:
    ref = json.loads(t.extractfile(META_MEMBER).read())
diff = {k: (meta.get(k), ref.get(k)) for k in ('cli_version', 'contexts', 'n_obs', 'n_vars', 'panel_id', 'perts_fingerprint', 'schema')
        if meta.get(k) != ref.get(k)}
if diff:
    raise SystemExit(f'package metadata differs from f23cf: {diff}')
print(json.dumps({'validate_vcc': 'ok', 'members': names, 'meta': meta, 'meta_equals_f23cf_except_nnz': True}, indent=1, default=str))
PY
grep -q '"validate_vcc": "ok"' "$STAGE/package_check.json" || die "validate_vcc did not report ok"

sha256sum "${IN_FILES[@]}" > "$RUN/f23cf_inputs_after.sha256"
cmp -s "$RUN/f23cf_inputs_before.sha256" "$RUN/f23cf_inputs_after.sha256" || die "an f23cf file changed during the build"
(cd "$STAGE" && sha256sum submission.vcc > sha256.txt)
cp "$RUN/prediction.build.json" "$RUN/compare_f23cf.json" "$STAGE/"
$PY - "$RUN" "$STAGE" "$F23C_SUB/prediction.build.json" <<'PY' | tee -a "$RUN/build.log"
import hashlib, json, subprocess, sys
from pathlib import Path
run, stage, ref_rec = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])

def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 24), b''):
            h.update(b)
    return h.hexdigest()
scripts = ['scripts/pipeline/build_f24a.sh', 'scripts/pipeline/build_streaming.py', 'scripts/pipeline/build_from_effects.py', 'scripts/pipeline/build_s10_streaming.py',
           'src/vcc26/emit.py', 'src/vcc26/challenge.py', 'scripts/pipeline/check_no_control_copies.py', 'scripts/pipeline/emitted_calls.py',
           'scripts/pipeline/compare_to_incumbent.py']
git = subprocess.run(['git', 'rev-parse', 'HEAD'], capture_output=True, text=True).stdout.strip()
dirty = subprocess.run(['git', 'status', '--porcelain', '--'] + scripts, capture_output=True, text=True).stdout.split('\n')
build = json.loads((run / 'prediction.build.json').read_text())
ref = json.loads(ref_rec.read_text())
cal = {c: {'f23cf_alpha': ref['contexts'][c]['alpha'], 'f23cf_B_over_claim': ref['contexts'][c]['rounds'][-1]['B_over_claim'],
           'alpha': build['contexts'][c]['alpha'], 'B_over_claim': build['contexts'][c]['rounds'][-1]['B_over_claim'],
           'rounds': len(build['contexts'][c]['rounds'])} for c in build['contexts']}
man = {'candidate': 'f24a = f23cf + --cis-repair (O5/O5b, JOURNAL 2026-11-02)', 'git_head': git,
       'uncommitted_scripts': [l for l in dirty if l.strip()], 'scripts_sha256': {s: sha(s) for s in scripts},
       'emitter': build['emitter'], 'inputs': build['inputs'], 'cis_repair': build.get('cis_repair'),
       'calibration_vs_f23cf': cal,
       'outputs': {'prediction_h5ad': {'path': str(run / 'prediction.h5ad'), 'sha256': sha(run / 'prediction.h5ad')},
                   'submission_vcc': {'path': str(stage / 'submission.vcc'), 'sha256': sha(stage / 'submission.vcc'),
                                      'bytes': (stage / 'submission.vcc').stat().st_size}},
       'checks': {'copy_check': json.loads((run / 'copy_check.json').read_text()),
                  'gates': {c: (run / f'gate_{c}.txt').read_text().strip().splitlines()[-1] for c in 'DEF'},
                  'compare_f23cf': json.loads((run / 'compare_f23cf.json').read_text()).get('summary'),
                  'validate': build.get('validate'), 'f23cf_inputs_unchanged': True}}
(run / 'candidate_manifest.json').write_text(json.dumps(man, indent=1))
(stage / 'candidate_manifest.json').write_text(json.dumps(man, indent=1))
print(json.dumps({'calibration_vs_f23cf': cal, 'package_sha256': man['outputs']['submission_vcc']['sha256']}, indent=1))
PY
echo "[$(ts)] DONE -- staged; submission is a separate, recorded decision" | tee -a "$RUN/build.log"
