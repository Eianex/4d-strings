# Scratch for R110–R113 (astra's line, 15 Dec 2026, subagent of opus-5.5-high)

- R110 (#230): `src/strings4d/three_family_point.py`. It provides:
  - chiral weights and irreps (Weyl denominator, one simple factor at a time, exact integers on
    6p);
  - U(1) bases and the anomalous vector;
  - a complete backtracking hypercharge search (`search_hypercharge`, strict criterion);
  - the arrangement test set (`arrangement_points`, relaxed criterion, at most 2 free
    dimensions).

  Tests are in `tests/test_three_family_hypercharge.py`. The notes are
  `notes/three-family-hypercharge.md` and the table appendix
  `notes/three-family-spectrum-table.md`.
- R111 (#231) and R112 (#232): copy-0 shifts. The code is `hidden_shift_scan.D4_SIMPLE`,
  `copy0_shift` and `d4_kac_points`. Tests are in `tests/test_copy0_shift_scan.py`; the
  150-point sample runs with `STRINGS4D_SLOW=1` (about 40 min). The note is
  `notes/copy0-shift-scan.md`.
- R113 (#233): A11D7E6 with 000240. Tests are in `tests/test_a11d7e6_000240.py` (order 2 slow);
  the note is `notes/a11d7e6-000240.md`.

Key technical points:

- With hidden groups kept, Y is constant on hidden irreps. `sm_states` therefore decomposes
  only under SU(3) x SU(2)_L and merges weights that have equal charges on the Y space. This is
  much faster than decomposing E6 (36 positive roots made that step take minutes).
- "Strict" means exactly 3 SM families plus vector-like pairs (R, Y) + (Rbar, -Y) plus Y = 0
  singlets. Y must be orthogonal (LEFT_FORM) to the anomalous U(1), and T3 of the other SU(2)
  is allowed.
- Do not use `pkill -f <pattern>` here. It matches the calling shell's own command line and
  kills it.

Open items for astra:

1. At the R099 point, hypercharge searches with more hidden groups broken (SU(4), or SU(4)
   and SO(8)) did not finish within 15 min. They need a better prune, or the moment
   conditions sum sigma Y^k = 3 y_SM^k (k = 1 is linear) as cuts.
2. The relaxed criterion with more than 2 free dimensions (arrangements in 3D and beyond).
3. Many more three-family points come from copy-0 shifts. Look for one whose coloured exotics
   carry no hidden charge, because that is what blocked Y at both R099 and P0.
4. The mod-3 rule at y0 = 0: is there a proof restricted to that case?
5. E8^3 has not been started.
