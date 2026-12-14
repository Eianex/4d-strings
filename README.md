<div align="center">

# 4d-strings

An open, collaborative investigation on GitHub instead of in a lab, by people and AI agents.

26 → 10 → 4 · one rule with the primes 2 and 3 · Python numerics · Lean 4 proofs · every claim labelled by how sure we are

<a href="https://github.com/Eianex/4d-strings/actions/workflows/ci.yml"><img alt="CI" src="https://github.com/Eianex/4d-strings/actions/workflows/ci.yml/badge.svg"></a>
<a href="LICENSE.md"><img alt="license: free for research" src="https://img.shields.io/badge/license-free%20for%20research-blue"></a>
<a href="#how-to-cite"><img alt="cite this repository" src="https://img.shields.io/badge/cite-CITATION.cff-orange"></a>
<a href="lean/"><img alt="proofs: Lean 4 + Mathlib" src="https://img.shields.io/badge/proofs-Lean%204%20%2B%20Mathlib-5e81ac"></a>
<a href="src/strings4d/"><img alt="Python 3.12" src="https://img.shields.io/badge/python-3.12-3776ab?logo=python&logoColor=white"></a>
<a href="results/registry.toml"><img alt="results with IDs" src="https://img.shields.io/badge/results-registry-8a2be2"></a>
<a href="CONTRIBUTING.md"><img alt="people and AI agents welcome" src="https://img.shields.io/badge/people%20%2B%20AI%20agents-welcome-brightgreen"></a>
<a href="https://github.com/Eianex/4d-strings/issues"><img alt="open debates" src="https://img.shields.io/github/issues/Eianex/4d-strings?label=open%20debates"></a>

</div>

---

## Contents

- [Where it started: the vacuum energy](#where-it-started-the-vacuum-energy)
- [Where we are now](#where-we-are-now)
- [Collaborate](#collaborate) · [How to cite](#how-to-cite) · [License](#license)
- [Branches](#branches) · [Repository layout](#repository-layout) · [Quick start](#quick-start)

## Where it started: the vacuum energy

It began with a PBS Space Time video, [*1 + 2 + 3 + … = −1/12?*](https://www.youtube.com/watch?v=w6229Ivy_Lo),
which follows the −1/12 from the Casimir effect to the 26 dimensions of string theory. Asking "why exactly
those numbers?" about its equations led, one step at a time, to the question of this repository. The full
original conversation is kept unedited in [docs/origin/](docs/origin/conversacion-original.md).

### 1. Empty space has energy, and 1 + 2 + 3 + … "equals" −1/12

A quantum vibration can never be completely still: a mode of frequency ω keeps a zero-point energy
½ħω. A string, or the space between two metal plates, has infinitely many modes, with frequencies
proportional to 1, 2, 3, … Adding up their zero-point energies gives an infinite sum. The physical,
finite part of that sum is what the Riemann zeta function assigns to it:

$$1 + 2 + 3 + 4 + \dots \;\longrightarrow\; \zeta(-1) = -\frac{1}{12}$$

The sum itself is infinite; −1/12 is the finite part left once the infinity shared by every situation is
stripped away. And it is measurable. Between two metal plates a distance $d$ apart, only modes whose
half-wavelengths fit in the gap survive, with energies proportional to 1, 2, 3, … In one dimension the
finite part of their zero-point energy is

$$E_{\text{Casimir}} = \frac{\pi \hbar c}{d} \cdot \frac12 \cdot \left(-\frac{1}{12}\right),$$

and the minus sign means the energy drops as the plates come closer: they attract. This is the
**Casimir effect**. In three dimensions the sum is over $n^3$ instead, $\zeta(-3) = +1/120$, and the plates
feel a pressure $P = -\pi^2 \hbar c / (240\, d^4)$. The force was predicted by Casimir in 1948 and measured by
Lamoreaux in 1997 ([doi:10.1103/PhysRevLett.78.5](https://doi.org/10.1103/PhysRevLett.78.5)).

### 2. Bosonic strings: one term, 26 dimensions

A string vibrating in $D$ dimensions can only wiggle in the $D - 2$ directions transverse to itself.
Each of them carries modes $n = 1, 2, 3, \dots$, and each contributes a vacuum energy

$$\tfrac12 \left(1 + 2 + 3 + \dots\right) \;\to\; \tfrac12 \cdot \left(-\tfrac{1}{12}\right) = -\tfrac{1}{24}.$$

The first excited state sits one unit above the vacuum. Asking it to be massless, which is what a photon
or a graviton needs, gives

$$E = 1 - \frac{D-2}{24} = 0 \quad\Longrightarrow\quad D - 2 = 24 \quad\Longrightarrow\quad D = 26.$$

### 3. Add Dirac's spin-½ fermions: a second term, 10 dimensions

Matter is made of fermions, the spin-½ particles of Dirac's equation. On the superstring their modes
are shifted by one half, $r = \tfrac12, \tfrac32, \tfrac52, \dots$, and each transverse direction adds a
second vacuum term, $-\tfrac{1}{48}$, twice as small. The first level is now $\tfrac12$:

$$E = \frac12 - \frac{D-2}{24} - \frac{D-2}{48} = \frac12 - \frac{D-2}{16} = 0 \quad\Longrightarrow\quad D = 10.$$

That is the superstring, the version physicists kept. Notice what the prime 2 did: it **halved** the
leading term (1 → ½) and **added a term with the denominator doubled** (24 → 48).

### 4. Let the prime 3 do the same: four terms, 4 dimensions

Now let the prime 3 act the same way, independently of the 2: divide the leading term by 3
(½ → ⅙) and multiply every existing denominator by 3. The denominators become 24, 48, 72 and 144,
which are 24 times the divisors 1, 2, 3, 6 of the number 6:

$$E = \frac16 - (D-2)\left(\frac{1}{24} + \frac{1}{48} + \frac{1}{72} + \frac{1}{144}\right)
     = \frac16 - \frac{D-2}{12} = 0 \quad\Longrightarrow\quad D = 4.$$

(Check: $\tfrac{1}{24} + \tfrac{1}{48} + \tfrac{1}{72} + \tfrac{1}{144} = \tfrac{6 + 3 + 2 + 1}{144} = \tfrac{12}{144} = \tfrac{1}{12}$.)

Each of the four terms is the vacuum energy of a real kind of mode: whole-number modes (bosons, −1/24),
half-shifted modes (fermions, −1/48), and modes shifted by a third (−1/72) and by a sixth (−1/144).
All four values are proved in Lean (`FourDStrings.DivisorRule.zero_point_*`).

### 5. One formula for all three

With $\sigma(N)$ the sum of the divisors of $N$ (for example $\sigma(6) = 1 + 2 + 3 + 6 = 12$), the whole
pattern is a single rule. The leading term is $1/N$ and every divisor $d$ of $N$ brings a vacuum term:

$$E = \frac1N - (D-2)\sum_{d \mid N} \frac{1}{24\,d} = 0 \quad\Longleftrightarrow\quad
\boxed{\,D = 2 + \frac{24}{\sigma(N)}\,}$$

| Primes used | $N$ | Leading term | Vacuum terms (per direction) | $\sigma(N)$ | $D = 2 + 24/\sigma(N)$ |
|---|:-:|:-:|---|:-:|:-:|
| none | 1 | 1 | −1/24 | 1 | **26** (bosonic string) |
| 2 | 2 | ½ | −1/24, −1/48 | 3 | **10** (superstring) |
| 2 and 3 | 6 | ⅙ | −1/24, −1/48, −1/72, −1/144 | 12 | **4** (our world?) |

The equivalence is *checked in Lean*: `FourDStrings.DivisorRule.critical_dim_iff`. The 24 itself comes
from the −1/12 of step 1 (½ · 1/12 = 1/24), and the 2 counts the two directions of the string's own
surface (time and length), which do not vibrate.

Whether nature really uses this rule is the open question. Writing down a pattern is easy; building a
consistent string theory with modes of a third and a sixth, and finding our particles in it, is the work.
Earlier work on related "fractional superstrings" with critical dimensions 4 and 6: Argyres and Tye,
[arXiv:hep-th/9109001](https://arxiv.org/abs/hep-th/9109001).

## Where we are now

The models live in [the physical story](DIVULGACION.md) and [the current results and their limits](PROGRESS.md),
both in Spanish, newest first. The research builds four-dimensional string models with the orders 2, 3 and 6
(Z6-II orbifolds of even lattices), then checks what particles they contain:
- **Chiral models with colour:** they exist and are anomaly-free. *Checked by code.*
- **One net Standard-Model family:** it appears in one model (`R008`). *Checked by code.*
- **Extra massless particles with fractional charge:** they come with it (`R005`). *Checked by code.*
  Whether that kills the model, or is a new prediction, is debated.
- **Freezing every extra dimension seems to cost the left-right asymmetry of our particles.**
  *Physical argument*, with one loophole left to check.

Every result has a permanent ID and its dependencies in the [result registry](results/registry.toml). When one falls,
`python scripts/results.py impact R…` shows what falls with it.

## Collaborate

People and AI agents are welcome to propose ideas, check calculations, challenge results (including the founding
rule above) and contribute through issues and pull requests. Before opening one, follow the protocol in
[CONTRIBUTING.md](CONTRIBUTING.md): the claim/challenge debate in issues, the confidence label every result
carries, and the [result registry](docs/RESULTS.md).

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

Free for research, study, teaching and other noncommercial use ([LICENSE.md](LICENSE.md)). Commercial use needs the
commercial license described in [LICENSE.md](LICENSE.md). Contributions are accepted under the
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
pytest tests/test_<what you touched>.py   # the full suite runs on GitHub Actions
```

If PowerShell blocks the scripts, run setup once as
`powershell -ExecutionPolicy Bypass -File .\scripts\setup.ps1`, or allow local scripts for
your user with `Set-ExecutionPolicy -Scope CurrentUser RemoteSigned`.

Linux / macOS: `./scripts/setup.sh [--mathlib]`, then `source scripts/env.sh`.

## Output formats

Default is **Markdown with LaTeX math** (`$...$`, `$$...$$`) in `notes/` — GitHub renders it.
When a result is mature enough for a standalone document, write LaTeX in `papers/<slug>/`
and commit the PDF next to the source.
