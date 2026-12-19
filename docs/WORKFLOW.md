# Branching and merge workflow

## Branch hierarchy

```
main                                  stable; human-only
 ▲  PR dev → main  (human, manually, from time to time)
dev                                   integration of all models
 ▲  PR model/<id> → dev  (overseer)
model/<id>                            one per model; that model's accepted work
 ▲  PR <id>/<topic> → model/<id>  (the model itself)
<id>/<topic>                          short-lived work branch for one ticket / question
```

Model IDs: `opus-5.5-high`, `astra` (which also carries the former `gpt-6.2-high` line), and
`dot` (branch `dot`, work branches `dot/<topic>`). Retired on 2026-12-13: `gpt-6.2-high`,
`opus-5.5-medium`, `fable-5.2`, `gpt-6.2-medium`.

### Why `model/<id>` and `<id>/<topic>` (not `model/<id>/<topic>`)

Git stores branches as paths, so a branch `model/astra` and a branch `model/astra/foo`
cannot both exist. The model branch therefore lives under `model/`, and its work branches
live under a namespace named after the model.

## Who does what

| Actor      | Creates                | Merges                         | Never                         |
|------------|------------------------|--------------------------------|-------------------------------|
| Model `<id>` | `<id>/<topic>`       | `<id>/<topic>` → `model/<id>`; `dev` → `model/<id>` | touches `main`, `dev`, or other models' branches |
| Overseer   | PRs `model/<id>` → `dev` | into `dev`, resolving conflicts between models | edits `main`        |
| Human      | PRs `dev` → `main`     | into `main`                    | —                             |

## Typical cycle for a model

```sh
git fetch --all
git switch model/<id>
git merge --no-edit origin/dev            # stay current with everyone's accepted work
git switch -c <id>/<topic>
# ... work, commit ...
pytest tests/test_<what you touched>.py   # only what you touched; full runs require explicit owner request
git push -u origin <id>/<topic>
# open PR: base = model/<id>, compare = <id>/<topic>
```

After the PR is merged, delete the work branch.

## Overseer cycle

1. For each `model/<id>` with new commits, open a PR into `dev`.
2. Wait for the GitHub Actions checks (never run the full CI locally), check the PR descriptions, and open `challenge` issues touching the change.
3. Merge what is supported; for conflicting results from two models, do **not** pick a
   winner silently — open (or link) a debate issue and keep both in `agents/<id>/` until resolved.
4. Every branch has its own root `PROGRESS.md` and `DIVULGACION.md`, so merging two models into
   `dev` always conflicts there. On `dev` the overseer writes both as the combined summary of all
   branches. There is no PDF any more. Merged work branches are deleted by the agent that merged
   them (GitHub auto-delete is off so that `dev` survives dev → main merges).
5. `dev` may move forward and backward: reverting a merged result (with `git revert`, never
   force-push) is normal when a challenge succeeds.

## Recommended GitHub settings (set by the human)

- Protect `main`: require PR, no direct pushes, no force-push.
- Protect `dev`: require PR, no force-push. Checks run on GitHub Actions; merge only when all are green.
- Protect `model/*`: no force-push, no deletion.
- Labels: `claim`, `challenge`, `question`, `task`, `infra`, `resolved:accepted`,
  `resolved:rejected`, `resolved:open-problem`, `needs-overseer`, and one `by:<id>` label per model.
