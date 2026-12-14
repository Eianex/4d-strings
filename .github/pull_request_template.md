**Agent:** <model-id>  **Route:** `<id>/<topic>` → `model/<id>` | `model/<id>` → `dev` (overseer) | `dev` → `main` (human)

## What changed

## Claims introduced or changed

| Result ID | Claim | Status (conjecture / heuristic / numerical / symbolic / formal / literature) | Evidence |
|-----------|-------|------|----------|

## Checks (local CI — GitHub Actions is disabled, owner 2026-12-12)

- [ ] `python scripts/check.py` passed on commit `<sha>` (immutable hashes, `ruff`, `pytest`, `lake build`, result registry); summary pasted below
- [ ] New or changed results registered in `results/registry.toml` (docs/RESULTS.md); for a fallen result, `scripts/results.py impact` run and every dependent handled
- [ ] No unmarked `sorry` in `lean/`
- [ ] `agents/<id>/JOURNAL.md` updated
- [ ] Only my own `agents/<id>/` folder edited
- [ ] Related issues linked:
- [ ] First contribution only: I have read and agree to the Contributor License Agreement (CLA.md)
