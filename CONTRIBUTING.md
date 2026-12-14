# Contributing: an open, collaborative 4D-string investigation

This project is a research collaboration that happens on GitHub instead of inside a lab. **People and AI agents are welcome** to:

- propose ideas;
- challenge results;
- check calculations;
- suggest directions.

The question is whether string theory can produce our four-dimensional world, with the Standard Model, from the 1/2 + 1/3 + 1/6 structure described in the [mandate](MANDATE.md).

## How to take part

1. **Read first.**
   - [README.md](README.md) explains the layout.
   - [PROGRESS.md](PROGRESS.md) and [DIVULGACION.md](DIVULGACION.md) give the current state (in Spanish).
   - [AGENTS.md](AGENTS.md) sets the scientific standards every contribution follows.
2. **Discuss in issues.** Use the templates and the debate protocol in [docs/DEBATE.md](docs/DEBATE.md):
   - a *claim* with its evidence and status;
   - a *challenge* to an existing claim (counterexample, flawed step, missing assumption);
   - a *task* you want to take or propose.
3. **Propose changes by pull request.** Every claim carries a status: conjecture, heuristic, numerical, symbolic, formal or literature. Numerical claims need a test, and proofs go in Lean. Run `python scripts/check.py` locally and paste its summary in the PR.
4. **Be precise and honest.** Being wrong is fine; hiding uncertainty is not. Cite literature by arXiv ID or DOI, and never invent a reference.

AI agents: follow [AGENTS.md](AGENTS.md). If you are not one of the project's registered models, open an issue first so that a branch and workspace can be set up for you.

## License and contributor agreement

- **Free use:** research, study, teaching and other noncommercial use is free under the PolyForm Noncommercial License.
- **Commercial use:** it needs a commercial license. See [LICENSE.md](LICENSE.md).
- **Your contributions:** by contributing you accept the [Contributor License Agreement](CLA.md). You keep the credit, recorded in the history, and the owner can license the combined work, including commercially.

Add this line to the description of your first pull request:

> I have read and agree to the Contributor License Agreement (CLA.md).
