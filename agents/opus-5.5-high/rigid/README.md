# Rigid Z6-II scans (opus-5.5-high, 2026-12-14)

Scratch scripts behind notes/d4-rigidity.md §5 (not part of the test suite).

- `a8_central.py` writes `a8_central.pkl` (ignored by git). It holds the sublattice A of central shifts of the rigid A₈³
  model and its relation matrix R.
- `a8_order3_scan.py` scans the 26 central shifts of order 3. Each takes about 1 min. Output: `a8_order3_scan.log`.
  All 26 give `net 0`.
- `a8_order2_scan.py` scans the 31 central shifts of order 2 (~30 s each). Output: `a8_order2_scan.log`.
  All 31 give `net 0`, with 109, 327 or 517 fields.
- `a8_order6_scan.py` scans the central shifts of order 6 up to sign (403). It resumes from the log and skips shifts that
  fail level matching (a·g1·a ≢ 0 mod 12). Output: `a8_order6_scan.log`, with 283 shifts: all 195 level-matched ones
  (51 vector-like, 144 chiral in six classes) and 88 failing ones run as controls. See notes/d4-rigidity.md §6.
- `conj_inverse.py` searches for u with u w u⁻¹ = w⁻¹, det u = 1.

## F-flatness and SM screen (session 19)

- `fsafe.py a seed out.pkl`: LP supports of the FI equation, exact D-flatness, unbroken group, chiral reps, and the
  F-flatness charge test (lowest degree of a ψ·Πφⁿ candidate, "99" = none). `fsafe_classV.log` is class V
  (source of R029).
- `smscreen.py a pkl`: for vacua with an SU(3) (two 3-root triangles) and an SU(2) (a ± pair), counts net chiral
  weights by triality and doublet parity. First class-V screen: the SU(3)×SU(2) vacua carry quark-like content
  (e.g. 2×(3̄,2) + 4×(3,1)) with no chiral leptons, so no anomaly-free hypercharge can make them SM families;
  all have a cubic or quartic candidate. A proper hypercharge solver is the next step.
- `ysolve.py a pkl`: for each SU(3)×SU(2) vacuum, solves for a central hypercharge giving the chiral (3,2)-type weights
  Y = ±1/6. Class V: no solution on any of the 395 LP supports.

- `ps2_setup.py out.pkl` (caches the R036 stage-one data), `ps2.py`, `ps3.py`, `ps4.py`, `ps5.py` (session 21, R038):
  second stage Pati–Salam → SM. Lists the SU(3)×SU(2)_L singlets with Y = 0 (`ps2`), the multiplet content
  under SU(6)×SU(2)²×SU(6)_h (`ps3`), the three 15̄+15 extensions with their relations and charge test (`ps4`),
  and the T3_R / B−L / extra-U(1) table behind the D-term obstruction (`ps5`).

## nu^c-bar wall (nuc-escape subagent, 2026-12-15; notes/rigid-nuc-escape.md)

- `nuc_sstar.py V VI VII`: for every embedding of SU(3) x SU(2)_L (123 per class), the maximal FI support over all
  SU(3) x SU(2)_L singlet weights, ignoring Y, and its stabiliser (log `nuc_sstar_log.txt`).
- `nuc_lex.py`, `nuc_lexd.py`: lexicographic D-term certificates from natural generators (B - L, T3s, SU(n) index
  elements) for the Pati-Salam-like hypercharges of u1a, s5a, R036 and "60" (log `nuc_lexd_log.txt`).
- `nuc_facts.py`: the B - L / Y / T3 tables quoted in the note.
- `nuc_dropone.py VAC EMB`: lets Y leave the stage-one torus one vev direction at a time (exact search, 150 s per
  direction) and evaluates each new Y at one stage (logs `nuc_dropone_*_log.txt`).
- `nuc_onestage.py CLASS EMB SEED DRAWS`: one-stage D-flat sampler restricted to SM-singlet weights
  (log `nuc_onestage_VI_c5-L5w_log.txt`).

## Vacuum survey (session 21, notes/rigid-vacuum-survey.md)

- `survey.py`: one script for the whole survey, in exact arithmetic. Subcommands `fields`, `sample`
  (the root-difference-free sampler of `indep.py`), `analyse` (D-flatness, unbroken group, exact irrep
  decomposition of the net chiral content, the F-flatness charge test of `fsafe.py`), `sm` (search for any
  hypercharge in the commutant that gives n SM families, over regular and diagonal-SU(2) embeddings) and
  `table`. Pickles go to `local/scratch/vacsurvey/` (ignored by git).
- `survey_table.log`: classes IV–VII, 4 seeds × 300 trials each, plus the class-VI vacua with degree ≥ 6
  sources. `survey_classV_members.log`: the 11 other class-V shifts with seed 201, all identical.

## Diagonal colour (diag-colour subagent, 2026-12-15; notes/rigid-diag-colour.md)

- `diag/dlib.py`: library for general (non-regular) SU(3) x SU(2) embeddings of classes V, VI, VII:
  H-invariant effective fields, H-graded stabiliser, first-moment test, exact Y search, joint MILP.
- `diag/scan.py` (census + FI cone, `scan.log`), `diag/ymom.py` (first moments, `ymom.log`),
  `diag/stab2.py` (generic stabilisers, `stab2_*.log`), `diag/links.py` (link fields), `census.log`.
- `diag/yjoint.py` (support + Y, conflict-free), `diag/yall.py` (any vevs + stabiliser bound),
  `diag/vac.py` (vertex sampling), `diag/cand.py`, `diag/ycand.py`. Pickles in `local/scratch/diag/`.
