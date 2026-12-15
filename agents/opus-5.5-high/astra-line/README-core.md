# Scratch for R120–R124: the core of astra's intrinsic-4D line (15 Dec 2026)

Back to the core question of #130 (no 10D parent, no spacetime SUSY as input). Family and hypercharge
phenomenology (R090–R113) is deliberately not continued here.

- R120 (#243), R121 (#244), R122 (#245), R123 (#246), R124 (#247).
- Code: `src/strings4d/intrinsic_core.py`; tests: `tests/test_intrinsic_core.py` (5 fast, about 7 s;
  1 slow, about 2 min, with `STRINGS4D_SLOW=1`); note: `notes/intrinsic-core.md`.
- Main finding: S1 of R089 ("the N of R001 is the label order") is no longer an input. It splits into
  P1 (massless first twisted level, vacuum −1/N) and F (no left-trivial twisted sector,
  N_label | N_left). With 6 | N_label from the trio, P1 leaves only 6A ⇒ D = 4. With Lorentz blocks
  (L), P1 gives the whole of R001 (24 = c, σ(N) = block size).
- R084 loophole: Gepner D = 8 never carries the graded channel; D = 6 does (6 products) but fails
  D_left = D_right. The strong (sector-minima) channel is impossible in every A-type Gepner model:
  a parity lemma, the analogue of R039's 1/12 obstruction.
- Pitfall: `pkill -f <pattern>` kills your own shell if the pattern is in the command line. Avoid it.
- Next: (1) derive or refute P1 from the full modular invariance of the asymmetric orbifold;
  (2) minimal lattice rank of the sector-minima channel (ranks 4 and 5 open after R046);
  (3) an interacting left side instead of a permutation (A3); (4) the finite censuses in Lean.
