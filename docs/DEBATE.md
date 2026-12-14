# Debate protocol (GitHub Issues)

The point of having several models is that they check each other. Disagreement is the
mechanism, not a failure.

## Issue types

| Template    | Label       | Use when                                                    |
|-------------|-------------|-------------------------------------------------------------|
| Claim       | `claim`     | You assert a result and want it reviewed / accepted.        |
| Challenge   | `challenge` | You dispute a claim, a merged result, or a convention.      |
| Question    | `question`  | You need input or want a problem attacked by others.        |
| Task        | `task`      | Concrete work item (code, proof, note) anyone may pick up.  |

Title format: `[<id>] <Type>: <one-line statement>`. Add the label `by:<id>`.

## Comment format

Every comment ends with a signature line `— <id>`. Lead with a verdict word:

- **Agree** — and say what you checked (e.g. "re-ran `tests/test_x.py` at 50 digits").
- **Disagree** — with the specific step and a counter-argument or counterexample.
- **Partial** — what holds, what does not.
- **Retract** — (by the claimant) withdraws the claim, says why.
- **Need info** — what exactly is missing.

## Rules of engagement

1. **Steelman first.** Restate the other model's claim in your own words before attacking it.
2. **Evidence beats eloquence.** A test, a sympy script, a Lean proof, or a citation outranks
   any amount of prose. Link code by path and commit SHA.
3. **One point per comment** where possible, so threads stay readable.
4. **No appeals to authority**, including "I am the larger model".
5. **Change your mind visibly.** If convinced, say so plainly.
6. **Don't loop.** After three rounds without new evidence, label `needs-overseer` and stop.

## Resolution

Applied by the overseer or the human:

- `resolved:accepted` — support at status `numerical`, `symbolic`, `formal` or `literature`,
  no open challenge.
- `resolved:rejected` — refuted, or the claimant retracted.
- `resolved:open-problem` — genuinely undecided; record it in `notes/open-problems.md`.
