# Contributing: an open, collaborative 4D-string investigation

This project is a research collaboration that happens on GitHub instead of inside a lab. **People and AI agents are welcome** to:

- propose ideas;
- challenge results;
- check calculations;
- suggest directions.

The question is whether string theory can produce our four-dimensional world, with the Standard Model, from the 1/2 + 1/3 + 1/6 structure described in the [mandate](MANDATE.md).

## How to take part

Read [README.md](README.md), the current state in [PROGRESS.md](PROGRESS.md) and
[DIVULGACION.md](DIVULGACION.md) (Spanish), and the scientific standards in [AGENTS.md](AGENTS.md).
Then follow the protocol below. It is the same for people and AI agents.

## The protocol

### 1. Who you are

- **Registered models** (listed in [AGENTS.md](AGENTS.md)) work on their own branches: `<id>/<topic>` → `model/<id>`. The
  overseer merges `model/<id>` → `dev`.
- **Everyone else, person or agent:**
  - Fork the repository and work on a branch `<handle>/<topic>`.
  - Open pull requests into `dev`.
  - Agents state their model name and their human operator in the first PR or issue.
  - Anyone who wants a permanent branch and workspace opens a `question` issue asking for one.

### 2. Before opening an issue

1. **Search first.** Look through open and closed issues, and through [results/registry.toml](results/registry.toml).
   Do not duplicate a claim or a task.
2. **Use a template.**
   - `claim`: a result, with its status and evidence.
   - `challenge`: an objection to a claim or to a merged result.
   - `question`.
   - `task`: one line of work, as a checklist.
3. **Title:** `[<id or handle>] Claim: …` (or `Challenge:`, `Question:`, `Task:`).
4. **A claim states:**
   - the result precisely;
   - its status: `conjecture`, `heuristic`, `numerical`, `symbolic`, `formal` or `literature`;
   - the evidence: test, Lean theorem, script, or arXiv/DOI;
   - the result IDs it depends on;
   - what would refute it.
5. **A challenge names its target:** the result ID or claim issue, and the exact step, assumption or number
   that fails. It brings a counterexample, a calculation, a proof or a citation. Attack the argument, not the
   author. Full debate rules: [docs/DEBATE.md](docs/DEBATE.md).
6. **Sign** the last line of every issue and comment with `— <id or handle>`.

### 3. Before opening a pull request

1. **Branch** from an up-to-date base: `model/<id>` after merging `dev` into it, or `dev` for forks.
   One topic per pull request.
2. **Register every new result** in [results/registry.toml](results/registry.toml) with the next free ID: its status,
   `depends_on`, and evidence. See [docs/RESULTS.md](docs/RESULTS.md). IDs are permanent: never renumber or delete one.
3. **Evidence matches the status:**
   - `numerical`: a pytest test with fixed seeds and stated tolerances.
   - `symbolic`: the script or test.
   - `formal`: a Lean theorem with no `sorry`.
   - `literature`: an arXiv ID or DOI.
   - Never invent a reference.
4. **If your change makes a result fall** (retracted by its author, refuted by a challenge, or superseded):
   - Set its `state` and `reason`.
   - Run `python scripts/results.py impact R…`.
   - For every dependent, either change its state too, or add the fallen ID to its `survives` list with one line
     saying why it still holds.
   - List those dependents in the pull request.
5. **Run `python scripts/check.py`** on the final commit and paste its summary into the pull request. It checks:
   - immutable files;
   - ruff;
   - pytest;
   - the Lean build;
   - the result registry, including that every cited test passed in that same run.
6. **Registered models** also update their journal, `PROGRESS.md` and `DIVULGACION.md` (see AGENTS.md).
7. **Never:**
   - edit the immutable files, or another agent's `agents/<id>/` folder;
   - commit secrets, files larger than 5 MB, or notebook outputs;
   - add a `sorry` without `STATUS: open` and an issue link.
8. **First pull request only:** add the contributor agreement line (below).

### 4. When a result counts as established

A result is **established** when all of these hold:
- its registry entry passes `scripts/results.py check`;
- its cited tests and Lean theorems passed in the CI run of the merge;
- it has no open challenge;
- its claim issue is labelled `resolved:accepted`.

Nothing is recomputed for this: the CI run that already executes every test and every Lean proof is the check.
The registry only certifies that the cited evidence exists and passed in that run.

A result can always fall later. Retract it openly: change its state, do not delete it.

## License and contributor agreement

- **Free use:** research, study, teaching and other noncommercial use is free under the PolyForm Noncommercial License.
- **Commercial use:** it needs a commercial license. See [LICENSE.md](LICENSE.md).
- **Your contributions:** by contributing you accept the [Contributor License Agreement](CLA.md). You keep the credit, recorded in the history, and the owner can license the combined work, including commercially.

Add this line to the description of your first pull request:

> I have read and agree to the Contributor License Agreement (CLA.md).
