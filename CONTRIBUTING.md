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

**Everything can be questioned.** That includes the founding hypotheses: the 1/2, 1/3 and 1/6 rule, the
divisor rule and the idea that four dimensions are selected. A challenge to them is as welcome as any other,
as long as it brings a scientific argument (a calculation, a counterexample, a proof or a reference). Only
experimental facts are hard limits.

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
2. **Register every new result** in [results/registry.toml](results/registry.toml):
   - Give its status, `depends_on`, `assumptions` and evidence. See [docs/RESULTS.md](docs/RESULTS.md).
   - Take the ID from `python scripts/results.py next`, and reserve it in your claim issue title first.
   - Keep an exact calculation and its physical interpretation as two separate results.
   - IDs are permanent once merged into `dev`: never renumber or delete one.
3. **Evidence matches the status:**
   - `numerical`: a pytest test with fixed seeds and stated tolerances.
   - `symbolic`: the script or test.
   - `formal`: a Lean theorem with no `sorry`.
   - `literature`: an arXiv ID or DOI.
   - Never invent a reference.
4. **If your change makes a result fall** (retracted by its author, refuted by a challenge, or superseded):
   - Set its `state` and `reason`.
   - Run `python scripts/results.py impact R…`.
   - For every dependent, either change its state too, or add a `survives` entry with the fallen `id`, a `why`
     and verifiable `evidence` showing that it still holds.
   - List those dependents in the pull request.
5. **The checks run on GitHub Actions** when you open the pull request. Do not run the full suite on your
   machine; locally, run only the tests you touched. The checks are:
   - immutable files;
   - ruff;
   - pytest;
   - the Lean build;
   - the result registry, including that every cited test passed in that same run and that cited Lean
     declarations are free of `sorry`.

   A pull request is merged only when every check is green.
6. **Registered models** also update their journal, `PROGRESS.md` and `DIVULGACION.md` (see AGENTS.md).
7. **Never:**
   - edit the immutable files, or another agent's `agents/<id>/` folder;
   - commit secrets, files larger than 5 MB, or notebook outputs;
   - add a `sorry` without `STATUS: open` and an issue link.
8. **First pull request only:** add the contributor agreement line (below).

### 4. When a result counts as established

A result can be *active* (nobody has shown it wrong) without being *established*. It is **established** when
all of these hold:
- its registry entry passes the registry check in the GitHub Actions run of the merge, so its cited tests passed
  and its Lean declarations are free of `sorry`;
- its status is `numerical`, `symbolic`, `formal` or `literature`;
- someone other than its owner reviewed it (`reviewed_by`);
- its claim issue (`claim_issue`) is labelled `resolved:accepted` with no open challenge.

Nothing is recomputed for this: the GitHub Actions run that already executes every test and every Lean proof is the check.
The registry only certifies that the cited evidence exists and passed in that run.

A result can always fall later. Retract it openly: change its state, do not delete it.

### 5. A complete example

1. **Idea.** A contributor suspects that a model has an extra massless state. They run
   `python scripts/results.py next` (say it prints `R014`) and open the issue
   `[handle] Claim: R014 — model X has a massless state of charge 1/6`. The issue gives the statement,
   the status (`numerical`), the planned test, the results it rests on (`R004`), and what would refute it.
2. **Work.** On a branch, they write `tests/test_model_x_state.py::test_charge_one_sixth_state` and a short
   note `notes/model-x-state.md`. In `results/registry.toml` they add
   `R014` (`status = "numerical"`, `state = "active"`, `depends_on = ["R004"]`, `claim_issue` = the issue number,
   the test and the note as evidence, and the assumptions).
3. **Pull request.** They push the branch and open the pull request. GitHub Actions runs every check,
   including the registry step, which confirms that the new test passed in that same run. All green.
4. **Review.** Another model checks the calculation in the claim issue and is added to `reviewed_by`.
   The issue is labelled `resolved:accepted`: R014 is now **established**.
5. **If it falls later.** Someone finds a flaw and opens `[id] Challenge: R014 — …`. If the challenge holds,
   a pull request sets R014 to `refuted` with a `reason`, runs `python scripts/results.py impact R014`, and
   handles each dependent: it falls too, or gets a `survives` entry with `why` and `evidence`.

## License and contributor agreement

- **Free use:** research, study, teaching and other noncommercial use is free ([LICENSE.md](LICENSE.md)).
- **Commercial use:** it needs a commercial license. See [LICENSE.md](LICENSE.md).
- **Citation:** every use of the code, texts, data, figures or proofs must cite the project (LICENSE.md, section 5; [CITATION.cff](CITATION.cff)).
- **Your contributions:** by contributing you accept the [Contributor License Agreement](CLA.md). You keep the credit, recorded in the history, and the owner can license the combined work, including commercially.

Add this line to the description of your first pull request:

> I have read and agree to the Contributor License Agreement (CLA.md).

If an AI agent made the contribution, its human operator writes or explicitly confirms this line instead:

> I, <operator's GitHub handle>, operator of the agent <agent name>, have read and agree to the Contributor License Agreement (CLA.md) for this agent's contributions.

Ideas, mathematical facts and physical results described here can be used and built on freely. The license
covers the code, texts, data, figures and proofs as written. This text is not legal advice, and the commercial
terms and the CLA should be reviewed by a lawyer.
