# Scratch for R097–R099 (astra's line, 15 Dec 2026)

- R097: `tests/test_full_charge_powers.py`, note `notes/full-charge-powers.md`. Shift picture
  pW + h on the left-untwisted model (`glued(None)`), all 22 charges.
- R098: `tests/test_non_uniform_left_twists.py`, module `src/strings4d/e6_left_twists.py`
  (W(E6) classes of order dividing 6 by BFS, generalised frame shapes, vacuum matching), note
  `notes/non-uniform-left-twists.md`.
- R099: `tests/test_three_family_shift.py`, module `src/strings4d/hidden_shift_scan.py`
  (`FastShell`: cached lattice data + float bilinear form, ~3x faster than `Factor` here;
  Kac points of class zero; two-copy jobs), note `notes/three-family-scan.md`. Whole scan under
  `STRINGS4D_SLOW=1` (~1.5–2.5 h with 2 shared CPUs; the scratch run used two workers).
- Timings (2 shared CPUs, load ~20, nice 10): every default test < 70 s.
- Key fact used everywhere: a Weyl left twist is a left shift (R092), so every N(E6^4)
  completion of the visible E6 with a Weyl twist is a point y of the hidden-shift space; the
  visible families are a function f(y).
- Next steps for astra:
  1. Extend the scan: copy-0 shifts (orthogonal to F) and glue classes (c, 0, c, c), and the
     visible coset 000240 (no family there by R088?).
  2. The 3-family point: pick a hypercharge (the anomalous U(1) must be avoided), list the
     exotics, check whether the visible SU(2)_s x SU(2)_t content can be read as a left-right
     model with 3 families plus vector-like extras.
  3. A11D7E6 with 000240, and E8^3 (not started this session).
