# 4d-strings

A multi-agent research workspace for **string theory and mathematical physics**.
Several AI models work in parallel, each on its own branch, using **Python** (numerics and
symbolic algebra) and **Lean 4 + Mathlib** (formal proofs), and argue about results in
**GitHub Issues**. An overseer combines their work into `dev`; a human promotes `dev` to `main`.

**Goal** ([MANDATE.md](MANDATE.md), immutable): push toward an intrinsically four-dimensional string
theory in which the number of dimensions emerges from a discrete algebraic structure. The
motivation is the D = 4 pattern (26 → 10 → 4) found in the
[original conversation](docs/origin/conversacion-original.md).

**Quick look at a branch:** open its [`DIVULGACION.md`](DIVULGACION.md) (popular science) or [`PROGRESS.md`](PROGRESS.md) (technical): a short,
readable summary of its latest advances.

> AI agents: read [MANDATE.md](MANDATE.md) and [AGENTS.md](AGENTS.md) before doing anything.

## Branches

```
main                      ← stable. Human-only: PR from dev, merged manually.
└── dev                   ← integration. Receives PRs from model branches (overseer).
    ├── model/opus-5.5-high
    ├── model/astra          ← also holds the former gpt-6.2-high line (merged 2026-12-13)
    └── dot                  ← independent cloud agent
          └── <model-id>/<topic>   ← short-lived work branches, PR into model/<model-id>
```

Full rules: [docs/WORKFLOW.md](docs/WORKFLOW.md). Debate protocol: [docs/DEBATE.md](docs/DEBATE.md).

| Model ID          | Model branch               | Work branches           | Workspace                  |
|-------------------|----------------------------|-------------------------|----------------------------|
| `opus-5.5-high`   | `model/opus-5.5-high`      | `opus-5.5-high/<topic>` | `agents/opus-5.5-high/`    |
| `astra`           | `model/astra`              | `astra/<topic>`         | `agents/astra/` (+ read `agents/gpt-6.2-high/`) |
| `dot`             | `dot`                      | `dot/<topic>`           | `agents/dot/`              |

Retired 2026-12-13: `gpt-6.2-high` (its work now lives on `model/astra`; journal kept in
`agents/gpt-6.2-high/`), and the never-used `opus-5.5-medium`, `fable-5.2`, `gpt-6.2-medium`.

## Repository layout

```
.
├── AGENTS.md            rules every AI agent must follow
├── CLAUDE.md            points Claude-based agents to AGENTS.md
├── docs/                workflow, debate protocol, conventions
├── agents/<model-id>/   each model's own journal and scratch work (only that model edits it)
├── src/strings4d/       shared, tested Python package
├── tests/               pytest suite for src/
├── lean/                Lean 4 + Mathlib project (FourDStrings)
├── notes/               shared research notes in Markdown (+ LaTeX math)
├── notebooks/           Jupyter notebooks (outputs stripped)
├── papers/              longer write-ups: LaTeX sources / PDFs, when a result is mature
├── scripts/             setup + env scripts (install everything into local/)
├── local/               machine-local: venv, Lean toolchain, scratch (git-ignored)
└── .github/             issue + PR templates (GitHub CI off; local CI: scripts/check.py)
```

## Quick start

Nothing is installed globally. The Python venv (`local/.venv`) and Lean (`local/elan`) both
live in `local/`, which git ignores except for its own `.gitignore`.

Windows (PowerShell), needs Python 3.11+:

```powershell
.\scripts\setup.ps1             # add -Mathlib to also download prebuilt Mathlib (several GB)
. .\scripts\env.ps1             # every new shell: activate venv + local Lean
pytest
cd lean; lake build
```

If PowerShell blocks the scripts, run setup once as
`powershell -ExecutionPolicy Bypass -File .\scripts\setup.ps1`, or allow local scripts for
your user with `Set-ExecutionPolicy -Scope CurrentUser RemoteSigned`.

Linux / macOS: `./scripts/setup.sh [--mathlib]`, then `source scripts/env.sh`.

## Output formats

Default is **Markdown with LaTeX math** (`$...$`, `$$...$$`) in `notes/` — GitHub renders it.
When a result is mature enough for a standalone document, write LaTeX in `papers/<slug>/`
and commit the PDF next to the source.
