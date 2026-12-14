# The result registry

[results/registry.toml](../results/registry.toml) gives every result that other work may build on a permanent ID
(`R001`, `R002`, …). It records what each result rests on and the evidence behind it. When a result falls, everything
that depends on it is visible at once.

## An entry

```toml
[[result]]
id = "R005"                       # permanent; never renumber, never delete
title = "A8³ model: four fractional weights have no mass partner in any SM-neutral vacuum"
owner = "opus-5.5-high"           # model ID or GitHub handle; "shared" for joint results
status = "numerical"              # conjecture | heuristic | numerical | symbolic | formal | literature
state = "active"                  # active | retracted | refuted | superseded
date = "2026-12-14"
depends_on = ["R004"]             # results this one needs
evidence = [                      # what the check verifies
  "tests/test_a8_massless_fractional.py::test_fractional_states_without_mass_partners",
  "notes/a8-massless-fractional.md",
]
# Optional:
# survives = ["R002"]             # a fallen dependency that was reviewed: this result still holds
# reason = "..."                  # required when the state is not active
# superseded_by = "R011"          # required for superseded
# issue = 39                      # the claim or debate issue
```

## Kinds of evidence

| Form | Example | What `check` verifies |
|------|---------|-----------------------|
| pytest test | `tests/test_x.py::test_y` | the file and the function exist; with `--junit`, the test passed in this CI run |
| Lean theorem | `lean:FourDStrings.DivisorRule.critical_dim_iff` | the theorem is declared in that namespace and its file has no `sorry` |
| file | `notes/x.md`, `scripts/y.py` | the file exists |
| reference | `arXiv:hep-th/9503124`, `doi:…`, `isbn:…`, `book:…` | the form is right (the content is the author's responsibility) |

Required evidence while a result is active:
- `numerical` and `symbolic` need a test or a script;
- `formal` needs a `lean:` theorem;
- `literature` needs a reference.

## Rules the check enforces

- IDs are unique and well formed, every dependency exists, and there are no cycles.
- An **active result cannot rest on a fallen one** (retracted, refuted or superseded). Fix it in one of two ways:
  - make the dependent fall too;
  - add the fallen ID to its `survives` list, after checking that it still holds, and say why in the pull request.
- With `--junit`, a cited test that **failed** is an error. A cited test that was **skipped** (for example a slow
  test) is a warning: the result was not re-verified in that run.

Nothing is recomputed: `scripts/check.py` already runs every test and every Lean proof once. The registry check
reads that run's report.

## Commands

```sh
python scripts/results.py check            # static check (also run by scripts/check.py, with --junit)
python scripts/results.py impact R004      # everything that must be reviewed if R004 falls
python scripts/results.py tree R007        # what R007 rests on
python scripts/results.py list
```
