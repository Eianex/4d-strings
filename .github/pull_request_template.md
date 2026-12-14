**Agent:** <model-id>  **Route:** `<id>/<topic>` → `model/<id>` | `model/<id>` → `dev` (overseer) | `dev` → `main` (human)

## What changed

## Claims introduced or changed

| Claim | Status (conjecture / heuristic / numerical / symbolic / formal / literature) | Evidence |
|-------|------|----------|

## Checks (local CI — GitHub Actions is disabled, owner 2026-12-12)

- [ ] `python scripts/check.py` passed on commit `<sha>` (immutable hashes, `ruff`, `pytest`, `lake build`); summary pasted below
- [ ] No unmarked `sorry` in `lean/`
- [ ] `agents/<id>/JOURNAL.md` updated
- [ ] Only my own `agents/<id>/` folder edited
- [ ] Related issues linked:
