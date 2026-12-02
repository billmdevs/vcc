#!/usr/bin/env bash
# VCC 2026 — public corpus downloads. All resumable (wget -c). Stage argument: 1|2|3|depmap
# Stage 1: Replogle trio (scPerturb/Zenodo) + Jiang 2025 (Zenodo) + DepMap expression  (~35 GB)
# Stage 2: X-Atlas/Orion processed (figshare+) or HF                                    (large)
# Stage 3: X-Atlas/Pisces (HF, 16 contexts)                                             (very large)
set -uo pipefail
RAW="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)/data/raw"
mkdir -p "$RAW"/{replogle,jiang2025,depmap,xatlas_orion,xatlas_pisces,nadig}
LOG="$RAW/download.log"
note() { echo "[$(date -u +%F' '%T)] $*" | tee -a "$LOG"; }

dl() { # dl <dir> <url> [outname]
  local dir="$1" url="$2" out="${3:-}"
  cd "$dir" || return 1
  if [ -n "$out" ]; then wget -c -q --show-progress --progress=dot:giga -O "$out" "$url" 2>>"$LOG";
  else wget -c -q --show-progress --progress=dot:giga "$url" 2>>"$LOG"; fi
  local rc=$?
  note "done rc=$rc  $url"
  return $rc
}

stage1() {
  note "=== stage 1 start"
  Z=https://zenodo.org/records/10044268/files
  dl "$RAW/replogle" "$Z/ReplogleWeissman2022_rpe1.h5ad?download=1" ReplogleWeissman2022_rpe1.h5ad
  dl "$RAW/replogle" "$Z/ReplogleWeissman2022_K562_essential.h5ad?download=1" ReplogleWeissman2022_K562_essential.h5ad
  dl "$RAW/replogle" "$Z/ReplogleWeissman2022_K562_gwps.h5ad?download=1" ReplogleWeissman2022_K562_gwps.h5ad
  J=https://zenodo.org/records/14518762/files
  dl "$RAW/jiang2025" "$J/DE_results_all_pathway.zip?download=1" DE_results_all_pathway.zip
  dl "$RAW/jiang2025" "$J/A_readme.txt?download=1" A_readme.txt
  dl "$RAW/jiang2025" "$J/Pathway_genelist.rds?download=1" Pathway_genelist.rds
  for p in IFNG TNFA TGFB INS IFNB; do
    dl "$RAW/jiang2025" "$J/Seurat_object_${p}_Perturb_seq.rds?download=1" "Seurat_object_${p}_Perturb_seq.rds"
  done
  depmap
  note "=== stage 1 complete"
}

depmap() {
  note "--- depmap: resolving latest expression matrix"
  cd "$RAW/depmap" || return 1
  # DepMap portal bulk-download API: JSON of all release files with direct URLs
  curl -sL "https://depmap.org/portal/api/download/files" -o files.json
  if [ ! -s files.json ] || ! grep -q Expression files.json; then
    note "depmap API v1 empty; trying downloads endpoint"
    curl -sL "https://depmap.org/portal/download/api/downloads" -o files.json
  fi
  uv run --no-project python - <<'PY' 2>>"$LOG"
import json, re, subprocess, sys, pathlib
p = pathlib.Path("files.json")
try:
    d = json.loads(p.read_text())
except Exception as e:
    print("depmap JSON parse failed:", e); sys.exit(1)
# handle both API shapes
entries = d if isinstance(d, list) else d.get("table", d.get("files", []))
cands = []
for e in entries:
    s = json.dumps(e)
    if re.search(r"OmicsExpressionProteinCodingGenesTPMLogp1|CCLE_expression", s):
        cands.append(e)
print(f"depmap candidates: {len(cands)}")
for e in cands[:5]:
    print(json.dumps(e)[:300])
PY
  note "--- depmap resolution logged (manual pick in next session if ambiguous)"
}

stage2() {
  note "=== stage 2: X-Atlas/Orion via HF (requires huggingface-cli; large)"
  cd "$RAW/xatlas_orion" || return 1
  uv run hf download Xaira-Therapeutics/X-Atlas-Orion --repo-type dataset --local-dir . 2>>"$LOG"
  note "=== stage 2 complete"
}

stage3() {
  note "=== stage 3: X-Atlas/Pisces via HF (very large)"
  cd "$RAW/xatlas_pisces" || return 1
  uv run hf download Xaira-Therapeutics/X-Atlas-Pisces --repo-type dataset --local-dir . 2>>"$LOG"
  note "=== stage 3 complete"
}

case "${1:-1}" in
  1) stage1;;
  2) stage2;;
  3) stage3;;
  depmap) depmap;;
  *) echo "usage: $0 [1|2|3|depmap]"; exit 2;;
esac
