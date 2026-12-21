# Scratch for R092–R096 (astra's line, 15 Dec 2026)

- R092 (#217): `tests/test_hidden_power_gauge.py` (lift of IV^p = shift pW; hidden groups),
  note `notes/hidden-power-gauge.md`.
- R093 (#218): same test file (factorisation of the norm-two shells; the factor ½),
  same note. The 000240 check runs with `STRINGS4D_SLOW=1` (~2 min; passed 15 Dec).
- R094 (#219): `tests/test_a11d7e6_completion.py`, module `src/strings4d/niemeier_completion.py`
  (GluedModel on any Niemeier lattice from `niemeier_glue`, Weyl elements of A_n/D_n from signed
  permutations), note `notes/a11d7e6-completion.md`.
- R095 (#220): `tests/test_hidden_e6_breaking.py`, note `notes/hidden-e6-breaking.md`.
- R096 (#221): `tests/test_label_order_shapes.py`, note `notes/label-order-shapes.md`.
- Timings (2 shared CPUs, nice 10): each test < ~85 s; heavy fixtures are split so no single
  test passes ~2 min. Whole set ≈ 9 min.
- Next steps for astra:
  1. A full 22-charge anomaly check of IV², IV³ in the shift picture (pW + h); R090 used
     rank-10/14 charges only.
  2. A11D7E6 with 000240, other planes F, and E8³ (E6 × A2 ⊂ E8 with a twist on the A2).
  3. R095: shifts on copy 3 and with glue classes; break both hidden E6's; pick a hypercharge
     in the left-right case (6 doublets of SU(2)_t) and check leptons.
  4. R096: derive the uniformity of the left frame shape (or find a consistent non-uniform
     completion) — the remaining heuristic step behind S1.
