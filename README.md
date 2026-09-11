# vcc26 — Arc Virtual Cell Challenge 2026

Campaign to win VCC 2026 (deadline: final entry by 2026-11-05 23:59 UTC).

- Plan: [docs/WINNING_PLAN_2026.md](docs/WINNING_PLAN_2026.md)
- Latest audit and execution results: [experiments/SEQUENCE_2026-09-10.md](experiments/SEQUENCE_2026-09-10.md)
- Scoring semantics: [docs/scoring_notes.md](docs/scoring_notes.md)
- Journal: [experiments/JOURNAL.md](experiments/JOURNAL.md)
- Data root: `~/vcc-data/` (never in git). 2025-season artifacts: `legacy2025/` + `~/vcc-data/legacy2025/`.

## Layout

```
src/vcc26/
  axis.py        # gene-axis mapping (corpus vars -> 2026 18,533-gene axis)
  io.py          # h5/h5ad streaming readers
  signatures/    # per-(corpus, context, target) LFC/DE signature extraction + library
  similarity.py  # context-similarity features (basal profiles, DepMap priors)
  backbone/      # statistical transfer model: LFC(g, target-ctx), sig-set S, n_sig model
  engine/        # count generation: NTC bootstrap + NB-consistent shifts + DE targeting
  evalx/         # exact scorer wrap (cell-eval2 vcc2026), reference scaling, LOCO-CV
  deep/          # source-only response programs and cross-screen transfer models
  submit/        # h5ad assembly, vcc prep/submit helpers
third_party/     # plain clones: cell-eval2, state (gitignored)
```

## Env

`uv sync --extra dev` (py3.11, torch 2.9.0+cu128). Submissions via `vcc` CLI (`uv tool install vcc-cli`).
