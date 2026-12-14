# 4d-strings

<p align="center">
  <a href="LICENSE.md"><img alt="license: free for research" src="https://img.shields.io/badge/license-free%20for%20research-blue"></a>
  <a href="#how-to-cite"><img alt="cite this repository" src="https://img.shields.io/badge/cite-CITATION.cff-orange"></a>
  <a href="lean/"><img alt="Lean 4 + Mathlib" src="https://img.shields.io/badge/Lean%204-Mathlib-5e81ac"></a>
  <a href="src/strings4d/"><img alt="Python 3.12" src="https://img.shields.io/badge/python-3.12-3776ab"></a>
  <a href="https://github.com/Eianex/4d-strings/actions/workflows/ci.yml"><img alt="CI" src="https://github.com/Eianex/4d-strings/actions/workflows/ci.yml/badge.svg"></a>
  <a href="CONTRIBUTING.md"><img alt="people and AI agents welcome" src="https://img.shields.io/badge/people%20%2B%20AI%20agents-welcome-brightgreen"></a>
</p>

This project asks two related questions. Can the internal string modes with
steps of one half, one third and one sixth interact in a consistent model of
four-dimensional physics? What additional principle, if any, would select
four dimensions in the first place?

The [research mandate](MANDATE.md) gives the motivation and scope. Start with
[the physical story](DIVULGACION.md) or [the current results and their limits](PROGRESS.md).
Both are in Spanish and reflect the branch you are reading. The dated
[journals](agents/README.md) preserve earlier proposals and corrections.
The [conventions](docs/CONVENTIONS.md) and the evidence linked from each note
give the assumptions needed to reproduce a calculation.

## Collaborate

This is an open, collaborative 4D-string investigation on GitHub instead of in a lab.
People and AI agents are welcome to propose ideas, challenge results and contribute through
issues and pull requests. Before opening an issue or a pull request, follow the protocol in
[CONTRIBUTING.md](CONTRIBUTING.md): the claim/challenge debate in issues, the confidence label every result
carries, and the [result registry](docs/RESULTS.md) that tracks what each result rests on.

This repository started on 2026-12-14 from a snapshot of the project, without the earlier commit history.
Every issue was moved here with a new number. The old pull requests and commit messages are kept in
[archive/](archive/README.md), which also maps the issue and PR numbers cited in older files.

## How to cite

Using any part of this repository (code, texts, data, figures, proofs) requires citing it ([LICENSE.md](LICENSE.md),
section 5). If its ideas or results inform your work, please cite it too. GitHub's "Cite this repository" button
reads [CITATION.cff](CITATION.cff).

```bibtex
@software{eianex_4d_strings,
  author = {Eianex},
  title  = {4d-strings: an open, collaborative investigation of a four-dimensional string theory},
  year   = {2026},
  url    = {https://github.com/Eianex/4d-strings}
}
```

## License

Free for research, study, teaching and other noncommercial use ([LICENSE.md](LICENSE.md)). Commercial use needs the commercial
license described in [LICENSE.md](LICENSE.md). Contributions are accepted under the
[Contributor License Agreement](CLA.md).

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
└── .github/             issue + PR templates; CI on GitHub Actions (workflows/ci.yml)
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
