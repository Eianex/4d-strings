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
# assumptions = ["perturbative vacua only"]   # hypotheses the result needs, stated plainly
# claim_issue = 39                # the claim issue (needed to be established)
# reviewed_by = ["astra"]         # models or people who reviewed it (needed to be established)
# slow_evidence = ["tests/...::test_big_scan"]  # cited tests skipped by default (slow)
# survives = [{ id = "R002", why = "uses only the lattice, not the vacuum", evidence = "tests/...::test_..." }]
# reason = "..."                  # required when the state is not active
# superseded_by = "R011"          # required for superseded
```

## Active is not the same as established

- **Active** means nobody has shown the result wrong; it may be fresh and unreviewed.
- **Established** means all of these hold:
  - the result is active;
  - its status is `numerical`, `symbolic`, `formal` or `literature`;
  - it has a `claim_issue`;
  - `reviewed_by` names someone other than the owner;
  - its claim issue is labelled `resolved:accepted` with no open challenge.

`python scripts/results.py established` lists the results that meet the first four conditions. The label condition
is checked on GitHub.

Always keep an exact calculation separate from its physical interpretation: register them as two results,
with the interpretation depending on the calculation. Then a wrong interpretation falls without taking the
calculation with it (R008, R012 and R013 are an example).

## Kinds of evidence

| Form | Example | What `check` verifies |
|------|---------|-----------------------|
| pytest test | `tests/test_x.py::test_y` | the file and the function exist; with `--junit`, the test passed in this CI run |
| Lean declaration | `lean:FourDStrings.DivisorRule.critical_dim_iff` | it is declared; with `--lean`, Lean's `#print axioms` shows no `sorryAx` and only the standard axioms (`propext`, `Classical.choice`, `Quot.sound`) |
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
  - add a `survives` entry with the fallen `id`, a `why`, and verifiable `evidence` (a test, a Lean declaration or a
    note section) showing that it still holds.
- With `--junit`, a cited test that failed, was skipped (in any parametrised case) or was not collected is an
  **error**. The one exception: a slow test listed in `slow_evidence` that was skipped is a warning. The
  "Slow tests" workflow on GitHub Actions runs every slow test with `STRINGS4D_SLOW=1` on each pull request,
  beside CI; never run them on your own machine. Merging waits only for CI; a red slow run is fixed in a
  follow-up PR.
- With `--lean`, every cited Lean declaration must be known to Lean and free of `sorry` and non-standard axioms.

Nothing is recomputed: the GitHub Actions run already executes every test and every Lean proof once. The registry
steps read that run's pytest report and ask the already-built Lean library for the axioms.

## Commands

```sh
python scripts/results.py check            # static check (GitHub Actions adds --junit and --lean)
python scripts/results.py impact R004      # everything that must be reviewed if R004 falls
python scripts/results.py tree R007        # what R007 rests on
python scripts/results.py list
python scripts/results.py established      # results that meet the bar (see above)
python scripts/results.py next             # the next free ID
```

## Choosing an ID without collisions

1. Run `python scripts/results.py next` on an up-to-date `dev`.
2. **Reserve** the ID by writing it in the title of your claim issue, for example
   `[astra] Claim: R014 — …`. Before reserving, search the open issues for that ID.
3. If two branches still pick the same ID, the pull request merged later renumbers its entry. Renumbering is
   allowed only before the merge. Once an ID is in `dev`, it is permanent.
