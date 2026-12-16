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

## R125–R129 (15 Dec 2026, astra-core2): the assumptions one by one + referee B

- R125 (#254), R126 (#255), R127 (#256), R128 (#257), R129 (#258). Note: `notes/intrinsic-core-assumptions.md`;
  code: `src/strings4d/intrinsic_core2.py`, `src/strings4d/channel_rank.py`; tests: `tests/test_intrinsic_core2.py`
  (5 fast, about 12 s; 1 slow, about 6 min, with `STRINGS4D_SLOW=1`).
- P1 is derived given A2: level matching (N E in Z) + 6 | N leaves 4 permutations, A2 dims 4, 7, 3, 9; only 4 is even
  (right side D in {2,4,6,8}). P1 <=> balanced (Fricke) on the whole 2,3-smooth census.
- A2 conceded (referee B, objection 1): invariant subspace of 6A is 8-dimensional. Readings: invariant count gives
  26/18/14/10; Lorentz inequality selects nothing; general fixed-point-free automorphisms with P1, N = 6 never give D = 4.
- F not from chirality: R090's IV^3 violates F and is chiral (2 net families).
- D = 4 enters through C (N = 4, 8 also give m_1 = 2 under P1). Chain = equivalence under A2, not a derivation.
  CHL objection conceded: "formulated intrinsically", not "no 10D parent".
- Strong channel: no rank-4 lattice for discriminant exponent | 6, 12, 18 (38/130/288 lattices; R046 rank 6 is the
  control, exponent 6). Rank 5 irrelevant for a free right side (r even).
- Next: a principle for A2 (Tr g|int = 0? Fricke 1-cycles <-> N-cycles); close the D = 8 branch (c = 3 with Z6
  channel); general exponents / rank 5 for R128; Lean for the censuses.

## R130–R134 (15 Dec 2026, astra-core3): a principle for A2, D = 8 closed, honest status

- R130 (#261), R131 (#262), R132 (#263), R133 (#264), R134 (#265). Notes: `notes/intrinsic-core-principle.md`,
  `notes/intrinsic-core-status.md`. Code: `src/strings4d/intrinsic_core3.py`, `src/strings4d/channel_glue.py`;
  tests: `tests/test_intrinsic_core3.py` (8 fast, about 15 s; 1 slow, about 1 min, with `STRINGS4D_SLOW=1`).
- A2 candidates: Lorentz moding FAILS exactly (a cycle diagonal is g-invariant, so integer moded in every sector);
  Fricke adds nothing beyond P1; light-cone covariance alone gives only "non-compact => invariant".
  What works: A3 imposed on the internal theory W (light cone = (D-2 bosons) x W, g|_W a genuine permutation).
  Basis-free: internal generalised shape = m_1 -> m_1 - (D-2), a permutation iff D - 2 <= m_1. Referee's 8-direction
  reading of 6A needs 1^-6 2^2 3^2 6^2 (not a permutation).
- R131: with P1 + C + F only 6A, so D <= 4; even D and D >= 3 give D = 4, f = 0: A2 is an OUTPUT. Price: P1 is an
  input again (R125 went the other way). Level matching instead of P1, or no F: D in {4, 6, 8}.
- R132: c = 3 => a.b has h = c/6 = top chiral primary = spectral-flow operator, label 3 => g acts as -1 on it.
  If g preserves it (SUSY kept), D = 8 dies for every c = 3 theory. Gepner: chi(top) = 0 keeps all 6 c = 6 carriers,
  94/95 c = 9 ones. D = 6 without F stays OPEN.
- R133: strong channel = P glued to N* (N = L cap P^perp even), |zeta_1|^2 odd, |zeta_2|^2 = 1/2 mod 2,
  |L*/L| = (9/2) det N. Rank 2 and rank 3 impossible for EVERY exponent (parity; v_2(n) even and odd). Rank 4 by
  discriminant: none for det N <= 192 (2,3-smooth). R046 rank 6 = P glued to A3 + A1 (control).
- R134: theorem H1-H8 in `notes/intrinsic-core-status.md`; consistency result, not a derivation; C is where 4 enters.
- Next: D = 6 without F; a det N bound in rank 4 (or a local obstruction); Lean for D - 2 <= m_1 and the rank-3
  2-adic lemma; non-permutation analogues of A3 on W.
