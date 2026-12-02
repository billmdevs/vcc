# Data layout

All project data lives in `data/` at the repo root. It is git-ignored and never committed. It was moved there from
`~/vcc-data` on 2026-11-17 by a rename on the same disk, so contents and internal layout are unchanged. Cold bulk
data stays on `/mnt/scidrive/` (4 TB SATA SSD); `data/raw` is a symlink into it. Sizes measured 2026-11-16.

Code reaches data through one constant, `vcc26.paths.DATA_ROOT` (`<repo>/data`, or the `VCC_DATA_DIR` environment
variable).

Run records inside `campaign/` and `submissions/` were not edited. They still spell locations the old way:
`~/vcc-data/X` is `data/X` now, and `scripts/<name>.py` is mapped to its new location by `scripts/INDEX.tsv`.
The frozen tags listed in `docs/ARCHITECTURE.md` also read `~/vcc-data`. To re-run an old driver or build from a
tag, give it the old location first:

```bash
ln -s "$HOME/devs/opus-dei/R&D/ai4science/vicells/vcc/data" ~/vcc-data
```

## Hazards of keeping data inside the repo

- **Never run `git clean -x` or `git clean -X` here.** Those delete ignored files, which now includes all of
  `data/`: the counted submission package, every run record and the atlases.
- `envs/` virtualenvs still run through `bin/python`, but their `activate` scripts and console-script shebangs name
  the old path. `tools/r-env` is a conda prefix and is not relocatable. Rebuild them, or use the symlink above.
- 435 absolute symlinks inside the tree (corpus overlays, the synthetic bundle, seven in `campaign/`) were rewritten
  as relative links so they survive the move. The same 4,001 of 4,044 links resolve as before.

## Directories

| Path under `data/` | Size | Role | Keep? |
|---|---|---|---|
| `CAMPAIGN_STATE.md` | 16 K | Authoritative state file of the final phase; final record at its top | keep |
| `challenge2026/` | 1.3 G | Validation bundle: controls for A/B/C, gene axis, panel | keep |
| `challenge2026_final/`, `challenge2026_final_download/` | 0.6 G each | Final bundle: controls for D/E/F, panel `vcc2026-test-1` | keep |
| `challenge_synth_def/` | 132 K | Synthetic D/E/F bundle used to rehearse the final pipeline | optional |
| `submissions/` | 133 G | 75 build folders, one per candidate; each holds `submission.vcc`, effects, build record | see below |
| `checkpoints/` | 278 M | Frozen archives for f22a and f22b (code, models, env, data hashes) | keep |
| `campaign/` | 757 G | 75 dated run folders (`YYYYMMDD…`): every experiment's inputs, arms, scores, receipts | see below |
| `raw/` → `/mnt/scidrive/vcc-data/raw` | 491 G | Downloaded public datasets (Orion, Replogle, Nadig, Feng, KOLF, T-cell, IGVF, GEO series) | keep until results |
| `atlas/` | 29 G | Pseudobulk atlases, one per screen: the inputs of every source effect | keep |
| `corpora/`, `corpus_xctx/`, `corpus_overlays/` | 14 G, 7.3 G, 9 M | Cross-context training corpus (18,509 targets x 15 screens x 2 halves) and overlays | keep |
| `signatures/` | 13 G | September signature library (per screen, per target LFC and DE) | keep |
| `loco/` | 57 G | September leave-one-context-out rehearsal runs | archive candidate |
| `legacy2025/` | 17 G | 2025-season artifacts | archive candidate |
| `pie_data/`, `pie_work/`, `pie_runs/`, `pie_cache/`, `pie_tmp/` | 37 G | Arc PIE model inputs and runs (refuted as a call head) | archive candidate |
| `envs/`, `tools/` | 15 G, 4.8 G | Isolated environments: `arc-state`, the R/monocle3 env, helpers | rebuildable |
| `cache/`, `work/`, `external/` | 3.3 G, 0.9 G, 10 M | Caches and scratch | rebuildable |

`/mnt/scidrive/` also holds `pie/` (PIE repo, venv, checkpoint) and `vcc-external/`.

## What must not change

- `submissions/20261102_claude_f24a/` — the counted final entry. Package sha256
  `46cb413a039e415a509e105e256ff684dbd4d2a3178c4774f03b126f73263c3f`, 3,208,263,680 bytes.
- `submissions/20261031_claude_f23c_F/` — the known-good fallback (f23cf), sha256 `db9754c2…9250b6`.
- `checkpoints/` and the inputs they hash.
- `campaign/20261023/board_audit/` — the audit of all validation uploads.

If Arc names the team a finalist, scores are validated and a methods description is required. Keep everything
until that is settled.

## Conventions

- One folder per build under `submissions/`, named `YYYYMMDD_<author>_<label>`; packages are immutable once uploaded.
- One folder per day or program under `campaign/`; pre-registrations and results are in the journal, keyed by date.
- Entry ids are captured at creation into `entry_<model>.txt` next to the package (`scripts/ops/vcc_submit_tracked.sh`).
- Environment variables that redirect inputs: `VCC_DATA_DIR` (the whole data root), `VCC_CHALLENGE_DIR` (bundle),
  `VCC_CORPUS_DIR` (corpus overlay).

## After the results

Not done, for Bill to decide. The largest reclaimable blocks are `campaign/` (757 G; most of it per-arm emitted
cells that can be regenerated from the recorded configs), `loco/`, `pie_*` and `legacy2025/`. The contents of
`campaign/` were listed, not audited folder by folder, so a deletion plan needs its own pass.
