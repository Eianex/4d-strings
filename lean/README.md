# Lean 4 formalisation

Lake project `FourDStrings`, depending on Mathlib.

## Setup

Lean is installed **inside the repo** at `local/elan` (never system-wide) by
`scripts/setup.ps1` / `scripts/setup.sh`. Then, in each shell:

```powershell
. .\scripts\env.ps1     # or: source scripts/env.sh   (sets ELAN_HOME=local/elan)
cd lean
lake exe cache get      # once: download prebuilt Mathlib (do NOT build Mathlib from source)
lake build
```

## Rules

- Every new file is imported from `FourDStrings.lean`, so `lake build` checks it.
- `sorry` is allowed on a model's own branches, **never** in a PR to `dev`, unless the
  declaration is tagged in a docstring with `STATUS: open` and linked to an issue.
- Bumping Mathlib: change `lean-toolchain` and `rev` in `lakefile.toml` together, to a
  Mathlib tag that matches the toolchain, run `lake update`, commit `lake-manifest.json`.
  Only one agent bumps at a time, via an issue labelled `infra`.
