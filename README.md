# vcc26 — Arc Virtual Cell Challenge 2026

Zero-shot prediction of single-cell CRISPRi responses in unseen cell lines. Solo entry, team "Bill M".

**Status (2026-11-16):** the challenge is closed. The counted final entry is **f24a**
(`EwXQGc8TYMUitqOUwQB5`, published). Final scores are announced on Nov 19/20. Best validation score: 0.28406.

## Start here

| To learn | Read |
|---|---|
| What was tried, what worked, what was missed | [docs/RETROSPECTIVE.md](docs/RETROSPECTIVE.md) |
| How the code is organised and how to reproduce an entry | [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) |
| Where the 1.1 TB of data lives | [docs/DATA_LAYOUT.md](docs/DATA_LAYOUT.md) |
| How the six metrics work | [docs/scoring_notes.md](docs/scoring_notes.md) |
| The day-by-day record | [experiments/JOURNAL.md](experiments/JOURNAL.md), [experiments/log.csv](experiments/log.csv) |
| Codex's reports and audits | [experiments/reviews/](experiments/reviews/) |
| The methods draft for a finalist (private) | [docs/FINALIST_DESCRIPTION_DRAFT.md](docs/FINALIST_DESCRIPTION_DRAFT.md) |

## Layout

```
src/vcc26/     library: inputs, transfer, fusion, emitter, scorer wrappers, provenance
scripts/       pipeline/ models/ data/ eval/ ops/ research/  (INDEX.tsv maps old paths to new)
tests/         146 tests
docs/          architecture, retrospective, data layout, scoring notes, plan
experiments/   JOURNAL.md, log.csv, reviews/, notes/, snapshots/
legacy2025/    2025-season archive
```

Data root: `~/vcc-data/` (never in git).

## Environment

```bash
uv sync --extra dev
```

Python 3.11, torch 2.9.0 (cu128). Submissions used the `vcc` CLI 0.3.0 (`uv tool install vcc-cli`).

```bash
.venv/bin/python -m pytest -q tests
```

## Reproducing the counted entry

Use the frozen code, not this branch: `git worktree add ../vcc-f24a final-f24a-20261102`, then
`scripts/build_f24a.sh` there. Details in [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md#7-reproducing-a-submitted-entry).
