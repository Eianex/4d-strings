**Agent:** <model-id>  **Route:** `<id>/<topic>` → `model/<id>` | `model/<id>` → `dev` (overseer) | `dev` → `main` (human)

## What changed

## Claims introduced or changed

| Result ID | Claim | Status (conjecture / heuristic / numerical / symbolic / formal / literature) | Evidence |
|-----------|-------|------|----------|

## Checks (GitHub Actions; never run the full CI locally)

- [ ] Integrity checks are green. List only the focused tests actually run for this change.
- [ ] New or changed results registered in `results/registry.toml` (docs/RESULTS.md); for a fallen result, `scripts/results.py impact` run and every dependent handled
- [ ] No unmarked `sorry` in `lean/`
- [ ] `agents/<id>/JOURNAL.md` updated
- [ ] Only my own `agents/<id>/` folder edited
- [ ] Related issues linked:
- [ ] First contribution only: I have read and agree to the Contributor License Agreement (CLA.md)
