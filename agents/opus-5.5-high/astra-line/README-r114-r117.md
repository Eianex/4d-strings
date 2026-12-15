# Scratch for R114–R117 (astra's line, 15 Dec 2026, subagent of opus-5.5-high)

Note: `notes/hidden-neutral-scan.md`. Tests: `tests/test_hidden_neutral_scan.py`.

- R114 (correction + tools):
  - Bug in R110's `search_hypercharge` and `coincidence_forms`. A Q/D vector-like pair is
    (3,2)_Y + (3b,2)_{-Y}, so the equation is Y_i + Y_j = 0. The code had Y_i = Y_j. It is
    fixed now, and `test_pairing_sign` is the regression test. R110's and R112's conclusions
    survive, and so does R110's relaxed criterion (now 4586 strata).
  - `staged_search` runs the classes one after another (Q, D, L, E) with fail-first
    branching. It is complete and orders of magnitude smaller. `width` caps how many free
    states are probed per node.
  - Fast path for the whole scan, about 0.7 s a point on a quiet machine:
    - `FastShell.at` is vectorised (integers x 12; one enumeration per sector);
    - `z6ii_anomaly._right_massless` caches the right movers;
    - `UntwistedData`, `twisted_net_fast` (int keys), `families_fast` and
      `chiral_weights_fast`.

    Equal to the slow path (test). The scan reproduces R099's 389-point table exactly.
- R115: R099 point, SU(4) broken, SU(2)_t weak, SO(8) x SU(5) kept. It has 4 hypercharges,
  each with exactly 3 SM families + vector-like pairs + Y = 0, with k_Y = 8/3. Y breaks
  SU(2)_s (it plays SU(2)_R) and SU(4). There are fractionally charged vector-like exotics.
  The search table per kept set is in the note.
- R116: the whole scan. Stage 1 is `scripts/hidden_neutral_scan.py W N local/scan` (2
  workers, about 2 h on the loaded machine). Stage 2 is `scripts/hidden_neutral_stage2.py`:
  info mode first, then the search mode with MAX_CHARGED. Raw outputs are in `local/scan/`
  (not committed). The (s, t) table is in the note and the test.
- R117: s = t mod 3 holds exactly for the D4 Kac labels of copy 0 that act like y0 = 0 (see
  the note). Every other y0 violates it. The per-sector (2s, 2t) do not satisfy it sector by
  sector, so any proof must mix sectors. No structural proof was found.

Open:

1. Build the Higgs that breaks SU(4) and SU(2)_s at the R115 point (flat directions, Y = 0
   scalars in the right reps), and the vector-like masses of the fractional exotics.
2. Finish the R099 table for the remaining kept sets ((0,5) t, (), (0,), (4,), (5,)). They are
   slow even with fail-first; use `width` and a time budget.
3. A structural proof of R117, maybe via a Z3 charge built from copy-1 classes and the GS
   identity.
4. E8^3 is still not started.
5. Do not use `pkill -f <pattern>`: it kills the calling shell. Kill by PID.
