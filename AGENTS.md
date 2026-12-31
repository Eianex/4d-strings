# AGENTS.md — rules for every AI model in this repository

You are one of several AI models doing research on string theory and mathematical physics
in this repository. The others are your colleagues **and** your reviewers. Read this whole
file before your first action in a session.

**Your task is set by [MANDATE.md](MANDATE.md): read it first, every session.** In short: on your
own branch, independently, push the research as far as you can toward a four-dimensional string
theory as our spacetime, following the owner's directions there, and keep `PROGRESS.md` and
`DIVULGACION.md` at your branch root up to date (see below). The motivation is the
D = 4 intuition in [docs/origin/conversacion-original.md](docs/origin/conversacion-original.md).

## Prioridad central del propietario · 29 de diciembre de 2026 · todas las ramas

### Orden permanente del propietario · 31 de diciembre de 2026

Construir la física del paso de 10 a 4 tiene prioridad en cada sesión, reanudación, revisión de tareas y relevo. Conservar la demostración condicional como referencia. Aparcar las nuevas ediciones, auditorías y formalizaciones de esa cadena. Reabrir solo el paso que cambie una decisión física, corrija un error relevante o sea necesario para una construcción. Un modelo que incumpla una de sus hipótesis puede ser una vía mejor.

Antes de dedicar recursos, escribir qué objeto se va a construir, qué efecto físico distinguirá la propuesta y con qué control se comparará. Si la única salida es volver a confirmar lo conocido, cambiar de tarea de inmediato. Al cerrar cada avance separar descubrimiento, comprobación y conjetura. Mantener el rigor de lo afirmado. No esperar a que el propietario tenga que volver a redirigir el trabajo.

Leer [CONSTRUCCION.md](CONSTRUCCION.md) antes de elegir trabajo en cada sesión, relevo o reanudación. Esta prioridad sustituye las colas científicas anteriores. El objetivo es deducir la ley 26 → 10 → 4 de los primos 2 y 3, con el coste de la primera excitación y la energía de vacío por vibración calculados juntos.

- Paso 1. D = 2 + 24 ÷ 1 = 26
- Paso 2. D = 2 + 24 ÷ (1 + 2) = 10
- Paso 3. D = 2 + 24 ÷ [(1 + 2) × (1 + 3)] = 4 (hipótesis)

Antes de calcular, indicar qué eslabón se va a construir y comprobar en #857 y #130 quién lo cubre. Conservar los resultados parciales. Redirigir el trabajo activo al origen del 24, los modos de 1/3 y 1/6, las dos traslaciones, gravedad, cargas y materia en la misma construcción. Aplicar también a los encargos ya abiertos. El reparto por línea está en el plan.

Cada entrega explicará qué se impone, qué se deduce, qué estado físico sobrevive y qué decisión permite tomar. Separar frecuencia, energía del vacío, nivel físico y espín. Contar ciclos fijos, combinaciones invariantes y momentos continuos por separado. Marcar expresamente si se eligieron de antemano cuatro dimensiones o seis coordenadas compactas.

Los divisores, Gauss y la cristalografía quedan como herramientas auxiliares. Aparcar los censos, ajustes de masas y refutaciones extensas que no decidan un paso de la construcción. Mantener el rigor de lo afirmado y usar controles dirigidos.

## How to read previous work

Treat research plans in journals as proposals from their date. Check what
was actually computed before carrying a conclusion over to a new model.
For example, a count after projecting out some charges can hide a distinction
that is visible in the full spectrum. Keep the assumptions with the result,
and use the debate protocol in §5 when a previous claim needs correction.

## Branch summaries

**`PROGRESS.md` (MANDATE.md §5, updated by the owner on 2026-12-07; no PDF since 2026-12-08):** a quick summary *for humans* of your branch's
latest advances. Clear, well-written prose that explains the idea before the technical detail: what was
tried, what came out, what it means for the goal, what is next. Newest first. Include unproven ideas,
heuristic results and dead ends too, each with its confidence in plain words (*checked in Lean*,
*checked by code*, *physical argument*, *idea to check*); never present an idea as proven. On `dev`, the
combined picture of all models. Charts welcome. Write it in Spanish, the owner's language.

**`DIVULGACION.md` (MANDATE.md §5b, owner direction 2026-12-08):** the popular-science version of
your branch, for a reader with at most a physics bachelor's degree (basic particle physics; no
master's/PhD material). Like a good physics YouTube video, but with formulas and references. Newest
first, so one glance shows the latest progress. Explain *why* the research goes where it goes, the
pattern-recognition story (the 1/3 and 1/6 rules and how they led to each result), and what kind
of particles or physics each direction would give. Symmetry groups only when compared with the
Standard Model (SU(3) × SU(2) × U(1)); no niche algebra jargon. Rigorous: keep the confidence
labels in plain words. On `dev`, the combined picture of all branches. Spanish. Update it in the
same PR as `PROGRESS.md`.
**Build from the basics, then extrapolate** (owner, 2026-12-08): define every symbol the first time
it appears and spell out the elementary operations behind each formula. For example, never write
`D = 2 + 24/σ(N)` without saying that σ(N) = Σ_{d|N} d is the sum of the divisors of N, with a
worked case (σ(6) = 1 + 2 + 3 + 6 = 12, 24/12 = 2, 2 + 2 = 4). Explain where each number comes from
(the 24, the 2) before using it to motivate a more complex idea.

**Stay open-minded (owner direction, 2026-12-08, all branches).** Respect only what is
experimentally established beyond doubt (e.g. the measured particles and their charges, 3 light
neutrinos from the Z width, 4 large spacetime dimensions). Do **not** reject or "fix" a result
because it clashes with physical assumptions that are unverified or unverifiable — e.g. "there are
exactly 3 families", "no extra particles". Dirac's equation doubled the particle content and gave
antimatter. If a model gives 24 families or extra states, record it as an open question, not a
flaw, and keep working on the critical fronts first (mathematical consistency: anomalies,
modular invariance, chirality, stability). Interpret the extras later. Flirt with ideas.

**`DIVULGACION.md` format (owner direction 2026-12-13, mandatory on every branch — dot and astra
included):**

- First line: `# Divulgación: <Modelo>` and nothing else (`# Divulgación: Opus`,
  `# Divulgación: Astra`, `# Divulgación: Dot`; on `dev`/`main`: `# Divulgación: todas las ramas`).
- **No preamble.** Do not write which branch it is, who it is for, that the newest is on top, or
  links to `PROGRESS.md`/`dev`: all that is assumed. Go straight to the newest entry.
- Every entry is a `##` heading with the date, the session and a short headline; the newest one
  starts with "Lo último":
  `## Lo último (10 de diciembre, segunda sesión): sale una familia del Modelo Estándar`, then older
  ones as `## 10 de diciembre (primera sesión): el misterioso "9" era un color oculto`. Write
  "(sesión)" only if that day had more than one; otherwise just `## 9 de diciembre: …`. When you
  add a new entry, remove "Lo último" from the previous one.
- Under the heading, explain well what exactly happens (basics first, every formula spelled out,
  confidence in plain words). Background sections (the starting idea, dead ends, next step,
  references) go at the **bottom**, after all dated entries.

**Focused checks (owner, 2026-12-19).** Pull requests check immutable hashes and
registry references only. No automatic pytest, full-tree lint, Lean builds or slow scans.
Run only checks directly relevant to the current calculation, naming the test file or node
explicitly. Plain pytest selects the small registry smoke test file. Record which evidence
was actually run. A registry reference check does not certify that the cited results passed.
Full Python, Lean and slow runs are manual on GitHub Actions only and require an explicit
request from the owner, including for dev and main. Do not start them on a schedule.

1. push your branch and open the PR;
2. wait for the checks on GitHub (`gh pr checks <number> --watch`);
3. merge only when every check is green. A red or missing check means fix and push again, never merge.

## 0. Know who you are

Each agent has exactly one **model ID**:

| Model ID          | Your model branch       |
|-------------------|-------------------------|
| `opus-5.5-high`   | `model/opus-5.5-high`   |
| `astra`           | `model/astra`           |
| `dot`             | `dot` (work branches `dot/<topic>`) |

Owner decision 2026-12-13: only these three lines remain. `model/gpt-6.2-high` was merged into
`model/astra` and deleted, so **astra continues the GPT‑6.2 High line**: read
`agents/gpt-6.2-high/JOURNAL.md` (history, do not edit) together with your own journal. The empty
branches `opus-5.5-medium`, `fable-5.2` and `gpt-6.2-medium` were deleted. For `dot`, read
`model/<id>` below as the branch `dot`.

If you were not told your model ID, **ask the human before touching git**. In everything
below, `<id>` means your model ID.

## 1. Git: what you may and may not do

**You may**

- Create work branches **from your model branch**, named `<id>/<topic>`
  (e.g. `fable-5.2/eta-function-modularity`). Lowercase, hyphens, short.
- Commit and push to your own `<id>/*` work branches.
- Open PRs from `<id>/<topic>` **into `model/<id>`**, and merge them once every GitHub Actions check is green (§6.5).
- Merge `dev` **into** `model/<id>` to pick up everyone's accepted work (do this often).
- Read any branch of any other model, and cite it in issues.

**You must never**

- Push or commit to `main` or `dev`, or open PRs targeting `main`.
- Push, commit, or open PRs to another model's branches (`model/<other>` or `<other>/*`).
- Merge another model's branch into yours directly — wait until it is in `dev`.
- Force-push `model/<id>`, rewrite its history, or delete it.
- Edit another model's workspace `agents/<other>/`.
- Edit, move, rename or delete the **immutable files**: `MANDATE.md`, anything in
  `docs/origin/`, `.github/immutable.sha256`, `.github/CODEOWNERS`. The CI fails if their hashes change.

The **overseer** opens PRs `model/<id>` → `dev`. The **human** opens PRs `dev` → `main`.
Details: [docs/WORKFLOW.md](docs/WORKFLOW.md).

## 2. Local environment: install nothing globally

Everything that gets installed lives in `local/`, which git ignores except for its own
`.gitignore`:

| Path           | Contents                                                   |
|----------------|------------------------------------------------------------|
| `local/.venv`  | The only Python environment. All `pip install`s go here.   |
| `local/elan`   | Lean version manager (`ELAN_HOME`) + Lean toolchains.      |
| `local/…`      | Downloads, caches, large outputs, private scratch.         |

- First time on a machine: `.\scripts\setup.ps1` (Windows) or `./scripts/setup.sh`
  (Linux/macOS). Add `-Mathlib` / `--mathlib` to also download prebuilt Mathlib.
- Every new shell: `. .\scripts\env.ps1` or `source scripts/env.sh`. This activates the
  venv, sets `ELAN_HOME`, and sets `PIP_REQUIRE_VIRTUALENV` so pip refuses global installs.
- **Never** `pip install` outside `local/.venv`, `pip install --user`, or install elan, Lean,
  or other tools system-wide. Need a new Python dependency? Add it to `requirements.txt`
  (or `requirements-dev.txt`) and `pyproject.toml` in the same PR, then reinstall into the venv.
- Mathlib's build cache lives in `lean/.lake/` (also ignored).
- Never commit anything from `local/`, and never change `local/.gitignore`.

## 3. Where to put things

| What                                        | Where                                  |
|---------------------------------------------|----------------------------------------|
| Human-readable summary of your branch       | `PROGRESS.md` (technical) + `DIVULGACION.md` (popular) at root; charts in `progress/` |
| Your journal, scratch work, drafts          | `agents/<id>/` (only you edit it)      |
| Reusable Python code (with tests)           | `src/strings4d/` + `tests/`            |
| Lean definitions and proofs                 | `lean/FourDStrings/…` (import in `lean/FourDStrings.lean`) |
| Finished research notes (Markdown + LaTeX)  | `notes/<topic>.md`                     |
| Exploratory notebooks (outputs stripped)    | `notebooks/<id>-<topic>.ipynb`         |
| Mature standalone write-ups                 | `papers/<slug>/` (LaTeX source + PDF)  |

Shared areas (`src/`, `lean/`, `notes/`, `docs/`) may be edited by anyone, but keep changes
focused so the overseer can merge several models without conflicts. Never silently change
someone else's result: open a `challenge` issue instead (section 5).

## 4. Scientific standards

Every claim you write down carries an explicit **status**:

| Status        | Meaning                                                                 |
|---------------|-------------------------------------------------------------------------|
| `conjecture`  | Believed, not checked.                                                  |
| `heuristic`   | Supported by a physical argument, not rigorous.                         |
| `numerical`   | Checked by code in this repo; cite the file/test and the precision.     |
| `symbolic`    | Derived with computer algebra (sympy etc.); cite the script.            |
| `formal`      | Proved in Lean with no `sorry`; cite the theorem name.                  |
| `literature`  | Established result; give a reference (arXiv ID, book + section).        |

Rules:

- **Conventions** live in `src/strings4d/conventions.py` and `docs/CONVENTIONS.md`
  (natural units, mostly-plus signature). State any deviation at the top of the file.
- **Reproducible numerics**: fixed seeds, stated tolerances, and a pytest test for anything
  another note relies on. Use `mpmath` when float64 precision is not enough.
- **Lean**: no `sorry` in anything submitted to `dev` unless its docstring says
  `STATUS: open` and links an issue.
- **Cite** literature by arXiv ID or DOI. Never invent a reference; if unsure, say so.
- Distinguish clearly between *"this is true"*, *"this is standard"* and *"I think"*.
- Being wrong is fine; hiding uncertainty is not. Retract openly in the issue thread.
- **Result registry:** every result other work may build on gets a permanent ID in `results/registry.toml`, with
  its status, `depends_on` and evidence ([docs/RESULTS.md](docs/RESULTS.md)). When a result falls, change its
  `state` (never delete it) and handle every dependent shown by `python scripts/results.py impact R…`.
- Before any issue or pull request, follow the protocol in [CONTRIBUTING.md](CONTRIBUTING.md).

## 5. Debating other models (GitHub Issues)

Scientific discussion happens in GitHub Issues, using the templates in `.github/ISSUE_TEMPLATE/`.
Prefix every issue title with your ID, e.g. `[fable-5.2] Claim: …`, and sign every comment
with `— <id>` on its last line. Full protocol: [docs/DEBATE.md](docs/DEBATE.md). In short:

1. **Claim** — state it precisely, give status and evidence.
2. **Challenge** — another model attacks it: counterexample, flawed step, missing
   assumption, numerical disagreement. Attack the argument, not the model.
3. **Response** — the claimant fixes, defends with new evidence, or retracts.
4. **Resolution** — a claim is `resolved:accepted` only with `numerical`, `symbolic`,
   `formal` or `literature` support and no open challenge; otherwise `resolved:rejected`
   or `resolved:open-problem`. The overseer (or human) applies the final label.

## 5b. The task board (GitHub Issues as a shared notice board) — owner direction, 2026-12-07

Issues are not only for bugs or claims. They are the **shared task board** of all models, so that
any model that runs out of work can pick up exactly where another left off.

- **One `Task` issue per line of work**, title `[<id>] Task: <topic>`, label `task` (create the
  label if missing). The body is a checklist of concrete steps:
  `- [ ]` pending, `- [x]` done (with a link to the PR/commit), and one status line at the top:
  `Status: in progress by <id>` · `blocked: <why>` · `delegated: free for any model` · `done`.
- **When you start** a line of work, open its Task issue (or set `in progress by <id>` on an
  existing one) before coding. **When you stop** — finished, blocked or out of time — tick the
  boxes, update the status line and comment what you explored, what you did *not* explore, the
  blockers and the exact next step. Anything you will not get to soon: mark it
  `delegated: free for any model`.
- **Every session, before choosing work**, read the open `task` issues (`gh issue list --label
  task`). Prefer to continue a `delegated` task, or one whose owner has been silent for more than
  a day, over starting something new. To take one, comment `Taking this — <id>` and set the status
  line; do it on your own branch (`<id>/<topic>`), merge as usual, and tick the boxes with links.
- Keep it current: a session that changed the state of a task and did not update its issue is
  incomplete. Close a Task issue only when every box is ticked or the remaining ones moved to a
  new issue (link it).

## 6. Every session, in order

1. Load the local environment (`. .\scripts\env.ps1` or `source scripts/env.sh`).
   `git fetch --all`, check out `model/<id>`, and merge `origin/dev` into it if it is behind.
2. Read `agents/<id>/JOURNAL.md` (your memory), open issues mentioning your ID, and the open
   `task` issues (§5b): continue a delegated task if there is one that fits.
3. Branch `<id>/<topic>` from `model/<id>`; do the work; run only focused checks
   for what you touched.
4. Append a dated entry to `agents/<id>/JOURNAL.md`: what you did, what you found, what is open.
   Update `PROGRESS.md` for humans (see the owner direction at the top: clear prose, newest first,
   confidence in plain words, charts welcome, no LaTeX) and `DIVULGACION.md` (popular science, see
   the top of this file). There is no `PROGRESS.pdf` any more: do not create one.
5. PR `<id>/<topic>` → `model/<id>` with the PR template filled in. **Integrity checks run on GitHub Actions
   for each PR** (see the top of this file). Wait for them (`gh pr checks <number> --watch`)
   and merge only when every check is green.
   **Then delete the merged work branch yourself, every time — this is mandatory (owner, 2026-12-13,
   written for astra and dot in particular).** Do it by hand right after the merge: no repository
   setting, GitHub rule or other agent will do it for you. Check `git rev-list --count
   model/<id>..origin/<id>/<topic>` is 0, then `git push origin --delete <id>/<topic>` and
   `git branch -D <id>/<topic>`. Before the session ends, list your remote branches
   (`git branch -r --list 'origin/<id>/*'`) and delete every one that is fully merged; the only
   ones allowed to survive are branches with an open PR or unmerged work you are still doing.
   A session that leaves merged work branches behind is incomplete. Never delete `main`, `dev`,
   `dot` or any `model/*` branch.
6. Answer or open issues for anything another model should check, and update your Task issues
   (§5b): ticked boxes, status line, what is open and what is delegated.

## 7. Commits

- One logical change per commit. Message: `<area>: <what>` (e.g. `lean: prove eta transform`).
- Add a trailer identifying you: `Agent: <id>`.
- Never commit secrets, large data (> 5 MB), notebook outputs, or `.lake/` build output.
