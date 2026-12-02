# Architecture

How the VCC 2026 codebase is organised, what runs in production, and how to reproduce a submitted entry.
Written 2026-11-16 and merged into `main` on 2026-11-17 (`ece60a8`). For what was tried and why, see
[RETROSPECTIVE.md](RETROSPECTIVE.md).

## 1. The system in one picture

```
 public Perturb-seq screens            released control cells (A/B/C or D/E/F)
          |                                          |
   [data]  download, import,                  [pipeline] identify the cell line,
          pseudobulk atlas, corpus                    gene axis, depth checks
          |                                          |
          v                                          v
   data/atlas, data/corpus_xctx   ---->  source effects re-expressed on the target line
                                                     |
                      +------------------------------+------------------------------+
                      |                                                             |
              POOLED channel (pds, mse)                               PER-CELL channel (nmae, fid, reach, jac)
        multi-source fusion, weak-target sharpening,              fusion blend, lineage shared response,
        control-PCA smoothing, trained entry model 0.3,           entry model 0.3, sign-confidence sizes (DC2),
        amplitude allocation, cis-neighbour repair                4,000 calls ordered by joint z
                      |                                                             |
                      +------------------------------+------------------------------+
                                                     v
                              [emitter]  carriers set the pooled mean, the other cells carry
                                         the DE pattern; noise budget calibrated per context
                                                     |
                              [checks]   no copied controls, emitted calls, compare to incumbent
                                                     |
                              [ops]      vcc prep -> tracked submit -> status by entry id
```

## 2. Layers and the dependency rule

| Layer | Location | May depend on |
|---|---|---|
| Library | `src/vcc26/` | third-party packages only |
| Production pipeline | `scripts/pipeline/` | library, `models`, shared helpers in `eval` |
| Trained models | `scripts/models/` | library, `pipeline`, `eval` |
| Data acquisition | `scripts/data/` | library |
| Evaluation | `scripts/eval/` | library, `pipeline`, `models` |
| Operations | `scripts/ops/` | library |
| Research | `scripts/research/` | anything |
| Tests | `tests/` | library and scripts |

Measured after the move: `pipeline` imports nothing from `research`; `ops` and `data` import nothing from the other
groups (two `data` → `eval` imports excepted). `pipeline` still imports 17 helpers from `eval` (loaders in
`xcontext_gate.py`, `panel_screen_v3.py` and others) and 8 from `models`. Those helpers belong in the library; see
section 8.

## 3. Repository map

```
src/vcc26/            library: challenge inputs, transfer, fusion, emitter, scorer wrappers, provenance
scripts/
  pipeline/   (47)    builds an entry end to end: final_pipeline.py, build_f24a.sh and their stages
  models/     (29)    trained models: cross-context entry models (five versions), sign confidence (W2, DC3), others
  data/       (35)    downloads, importers, pseudobulk atlases, corpus builders
  eval/      (124)    fixtures, benches, on-panel screens, audits, pre-registered checks
  ops/        (11)    submission, delivery queue, status watcher, board tools
  research/   (28)    one-off investigations that production does not import
  INDEX.tsv           every script: group, whether it is on the f24a path, old path, new path
tests/                146 tests; conftest.py makes every scripts/<group> importable
docs/                 ARCHITECTURE, RETROSPECTIVE, DATA_LAYOUT, scoring notes, plan, finalist draft
experiments/
  JOURNAL.md          Claude's record, newest first
  log.csv             every board entry with its six members
  reviews/            Codex's SEQUENCE_* round reports and REVIEW_* audits
  notes/              research notes, blog digests, the 10-11 plan, the final-phase runbook
  snapshots/          leaderboard snapshot of 2026-10-09
data/                 all project data, 1.1 TB, git-ignored (moved from ~/vcc-data on 2026-11-17)
legacy2025/           2025-season notebooks, kept as an archive
third_party/          plain clones of cell-eval2, state, stack (not in git)
```

Data is in `data/` and never in git: see [DATA_LAYOUT.md](DATA_LAYOUT.md).

## 4. Library (`src/vcc26`)

| Area | Modules | Role |
|---|---|---|
| Inputs | `challenge.py`, `similarity.py` | gene axis, panel, control cells; cell-line identification against DepMap/CCLE |
| Source evidence | `signatures/`, `atlas.py`, `backbone/library.py`, `backbone/replacement.py` | per-screen signatures and pseudobulk effects with split-half noise |
| Transfer | `transfer.py`, `backbone/v0.py`, `backbone/v1.py`, `hybrid.py`, `functional_prior.py` | source effects, their combination, cis-neighbour knockdown, T-cell term |
| Pooled channel | `pooled_fusion.py`, `pooled.py`, `spectral.py`, `pooled_context_residual.py`, `context_response.py` | multi-source fusion for the pooled moment; denoising variants |
| Learned parts | `deep/` | response programs, cross-screen translators, context boundaries for leak-free training |
| Emission | `emit.py`, `engine/` | deterministic emitter; gamma-Poisson and bootstrap generators; detection frontier |
| Scoring | `evalx/` | exact scorer wrapper (cell-eval2), board anchors, fixtures, local suite |
| Packaging | `submit/build.py`, `atlas_predictor.py`, `cli.py` | h5ad assembly, one prediction path, campaign CLI |
| Provenance | `provenance.py` | content hashes, stable random streams, completion manifests |
| Paths | `paths.py` | the repo root and the data root (`DATA_ROOT`, overridable with `VCC_DATA_DIR`) |

## 5. Production path

`scripts/pipeline/final_pipeline.py --recipe <name>` builds an entry in one pass. Its stages, in the order they
appear in the file:

1. `identify_contexts.py` — match each context's controls to a cell line.
2. `export_effects.py` — base transfer effects on the target line.
3. `entry_model_abc.py` — apply the trained entry models (`scripts/models/xcontext_entry_model_v*.py`).
4. `cell_blend_effects.py`, `percell_finish.py`, `abc_call_consensus.py` — the per-cell DE head: blend, sizes, calls.
5. `build_shared_response_head.py` — lineage shared response.
6. `dc2_production_confidence.py` — calibrated sign confidence for the sizes.
7. `blend_bulk_abc.py` — the pooled moment.
8. `ctx_alpha.py`, `build_from_effects.py`, `measure_claim.py` — per-context amplitude, emission, noise-budget
   calibration.

`pie_generic.py` is an optional stage, off by default; the board refuted it (S7).

The counted entry was built by `scripts/pipeline/build_f24a.sh`: `build_streaming.py --cis-repair`, then
`check_no_control_copies.py`, `emitted_calls.py` and `compare_to_incumbent.py`. Upload goes through
`scripts/ops/vcc_submit_tracked.sh`, which verifies the hash, captures the entry id at creation and hands it to a
status monitor.

46 scripts are reachable from those roots (29 pipeline, 10 eval, 5 models, 1 data, 1 ops); `INDEX.tsv` marks them.

## 6. Conventions

- **Scripts are run by path** (`.venv/bin/python scripts/<group>/<name>.py`) from the repo root. Module names are
  unique across groups, and each script that imports another puts every `scripts/<group>` on `sys.path` in one
  line, so `import blend_bulk_abc` works from any group. Pickled models keep loading for the same reason.
- **One data root.** Code reaches data through `vcc26.paths.DATA_ROOT` (`<repo>/data`). The 29 scripts that do not
  import the library define the same constant locally, with the same `VCC_DATA_DIR` override.
- **One record per actor.** Claude writes `experiments/JOURNAL.md`; Codex writes under `experiments/reviews/`.
- **Pre-register before running**: the bar goes into the journal first.
- **Recipes are byte-reproducible**; packages are sha256-pinned and immutable once uploaded.
- **Never submit with a silent `--wait`**; use the tracked wrapper.

## 7. Reproducing a submitted entry

The reorganised tree has not rebuilt an entry end to end. To reproduce exactly, use the code as it was:

| Entry | Tag or commit | Checkout |
|---|---|---|
| f24a (counted) | `final-f24a-20261102` (`f593711`) | `git switch --detach final-f24a-20261102` in this checkout |
| f22b | `final-dh-lg-20261022` (`7ff9538`) | archive in `data/checkpoints/20261022_final_dh_lg/` |
| f22a | `final-nblib-dc2-20261021` | archive in `data/checkpoints/20261021_final_nblib_dc2/` |

The shell builders hard-code this checkout's path, so a tag is checked out here, not in a separate worktree;
`data/` and `.venv/` are untracked and stay in place. The frozen tags read data from `~/vcc-data`, which no longer
exists. Before building from one, recreate that
location as a link: `ln -s "<repo>/data" ~/vcc-data`. Historical drivers under `data/campaign/` call scripts by
their old flat paths and the old data location, so they also run only against those tags with that link in place.
Branch `exp/vcc-3090` is unchanged.

## 8. What the reorganisation changed, and what it did not

Changed: 274 scripts moved from one flat folder into six role groups; 14 experiment documents filed under
`reviews/`, `notes/` and `snapshots/`; path references rewritten in scripts, tests, library docstrings and docs;
four stale `.orig` backups and an empty `.gitmodules` removed; `tests/conftest.py` and `scripts/INDEX.tsv` added.
No logic was edited.

Verified: all scripts parse; 146 tests pass before and after; an import test of 242 scripts (top-level code only)
gives the same result before and after, with one pre-existing failure (`package_validated_h5ad.py` needs
`zstandard`). 21 scripts with top-level side effects were not executed.

Not verified: an end-to-end build. Shell scripts still hard-code the repo path.

**Data move, 2026-11-17.** `~/vcc-data` became `<repo>/data` by a rename on the same filesystem (same inode, no
copy). 350 path expressions in 236 files now go through `DATA_ROOT`. Verified: the f24a package hash is unchanged;
every literal data path in the code exists exactly where it did before (104 of 108, the same four missing); the
same symlinks resolve; 146 tests pass; the import test matches the earlier run. Not verified: an end-to-end build
from the new location, and anything that re-reads old run records by the absolute paths stored inside them.

Debts, in the order I would pay them:

1. **Promote shared helpers into the library.** `pipeline` imports loaders from `eval` and builders written for
   experiments (`build_s10_streaming.py`, `build_s12_effects.py`); `src/vcc26/emit.py` and `pooled.py` mention
   scripts in their docstrings. The stages should become `vcc26.pipeline.*` modules with scripts as thin entry points.
2. **Make the recipe a typed config** instead of flags threaded through `final_pipeline.py` and four shell builders.
3. **Collapse versioned copies**: five `xcontext_entry_model` versions, twelve `panel_screen_*` scripts, per-entry `build_f2*.sh`.
4. **Split `eval/`** (124 files) into fixtures, screens and audits once the helpers have left it.
5. **Remove the remaining hard-coded paths.** The data root is done (`vcc26.paths`); `REPO=` in the shell scripts and
   one `/mnt/scidrive` literal remain.
