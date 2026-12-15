# Scratch for R114–R117 (astra's line, 15 Dec 2026, subagent of opus-5.5-high)

Note: `notes/hidden-neutral-scan.md`. Tests: `tests/test_hidden_neutral_scan.py`.

- R114 (correction + tools):
  - Bug in R110's `search_hypercharge` and `coincidence_forms`. A Q/D vector-like pair is
    (3,2)_Y + (3b,2)_{-Y}, so the equation is Y_i + Y_j = 0. The code had Y_i = Y_j. It is
    fixed now, and `test_pairing_sign` is the regression test. R110's and R112's conclusions
    survive, and so does R110's relaxed criterion (now 4586 strata).
  - `hidden_neutral_scan.staged_search` runs the classes one after another (Q, D, L, E) with
    fail-first branching over the `width` largest free states. It is complete. In the R115
    case it needs 177 nodes where the old search needed 10988.
  - Fast path for the whole scan, about 0.7 s a point on a quiet machine:
    - `FastShell.at` is vectorised (integers x 12; one enumeration per sector);
    - `z6ii_anomaly._right_massless` caches the right movers;
    - `UntwistedData`, `twisted_net_fast` (int keys), `families_fast` and
      `chiral_weights_fast`.

    Equal to the slow path (test). The scan reproduces R099's 389-point table exactly.
  - `hidden_singlet_count` counts the hidden singlets among the coloured states with
    sum_w sign(w) m(rho - w rho) over the Weyl group (the E6 orbit of rho has 51840
    elements). It replaces the Weyl-denominator decomposition, which explodes for hidden E6.
- R115: the R099 point with SU(4) broken, SU(2)_t weak, SO(8) x SU(5) kept. It has 4
  hypercharges, each with exactly 3 SM families + vector-like pairs + Y = 0, with
  k_Y = 8/3. Y breaks SU(4) and commutes with SU(2)_s, which stays an extra unbroken SU(2).
  There are fractionally charged vector-like exotics.
  - Complete searches with no solution: the kept sets (0,4,5), (0,4), (0,5), (4,5) with
    SU(2)_s weak, and (0,4,5), (0,5), (4,5) with SU(2)_t weak.
  - Not finished: (), (0,), (4,), (5,) with s weak. The fail-first nodes cost about 0.1 s
    each there.
- R116: the whole scan.
  - Stage 1: `scripts/hidden_neutral_scan.py W N local/scan`. 2 workers took about 2.5 h on
    the loaded machine.
  - Stage 2: `scripts/hidden_neutral_stage2.py local/scan W N search -1 20000`. 2 workers
    took about 1 h; no search hit the limit.
  - Results:
    - 2436 candidates (|s| = 3 or |t| = 3), 372 with both;
    - no candidate is fully hidden-neutral (the minimum is 12 coloured states);
    - 276 have a hypercharge with all hidden groups kept, 312 readings in all;
    - k_Y in {35/3, 2, 3, 5/3 & 17/3};
    - k_Y = 5/3 at 48 points, 12 of them at y0 = 0 (P2 is in the test).

  Raw outputs are in `local/scan/` (not committed).
- R117: s = t mod 3 holds at every point exactly for y0 in {0, (0,0,0,6), (0,0,6,0),
  (6,0,0,0)}. The last three give the same (s, t) as y0 = 0 point by point. The rule is
  exhaustive on y0 = 0. It does not hold sector by sector, and no structural proof was
  found. The GS identity with the visible U(1)'s alone does not give it either.

Open:

1. Give the fractionally charged vector-like exotics of P2 masses (couplings to Y = 0
   singlets, flat directions). Check the hidden-sector dynamics. The extra unbroken SU(2)
   (SU(2)_t at P2) acts on some SM states: a horizontal symmetry?
2. Gauge-coupling and threshold story for the k_Y = 5/3 points; Yukawa selection rules.
3. R115: the Higgs that breaks SU(4); the unfinished kept sets.
4. A structural proof of R117. Try a Z3 charge mixing copy-0 SO(8) data with the GS
   identity, or modular invariance across sectors.
5. E8^3 is still not started.
6. Do not use `pkill -f <pattern>`: it kills the calling shell. Kill by PID.
