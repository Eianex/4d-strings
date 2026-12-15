# Census vacua: scratch scripts (opus-5.5-high subagent, 2026-12-15)

Note: `notes/rigid-census-vacua.md`. Library: `src/strings4d/rigid_census_vacua.py`. Test:
`tests/test_rigid_census_vacua.py`.

The scripts read the census pickles (`census_*.pkl`, `models_*.pkl`, `three_family.pkl`, `walls.pkl`
from `../census.py`, `../models.py`, `../walls.py`; not committed) from `$CENSUS_PKL`. Run them with
`./run.sh LOG script args` (nice 10, 30-minute cap).

| script | what |
|---|---|
| `cv.py` | loader: census model -> exact `rigid_wl_three.Model`, twist / H labels, vertices, rules; Weyl classes of the three-family embeddings |
| `hyp.py` | exact hypercharge faces (K free H roots), minimal flats, vacuum bound (all candidates, D-flat ones) |
| `charges.py` | SM multiplets of a hypercharge and their electric charges |
| `vac.py` | MILP for a minimal conflict-free D-flat SM support (optionally cubic-safe, `FEAS` = feasibility only) |
| `vac2.py` | exact Caratheodory reduction of conflict-free D-flat sets (same span, same unbroken group), kernel-1 attempts, source counts |
| `fterms.py` | degree-bounded exact F-term sources of the vac2 supports, with the rules |
| `towers.py` | all-order source towers of a kernel-1 support (first version; see `towers2.py`) |
| `rank.py` | cheap filters on the other three-family models without an anomalous U(1) (K = 0 face) |
| `top.py` | details of the SM-compatible hits of `rank.py`: k_Y, D-flat stabiliser, fractional multiplets |
| `mkrec.py` | turn the integer-charge hits into hyp-style records (`hyp_<tag>_K0.pkl`) |
| `towers2.py` | all-order source towers of kernel-1 supports with the rules; "F-flat through degree" |
| `hidden.py` | hidden-group charges of the SM multiplets |
| `dump.py` | print exact test data (embedding, Y, support indices, weights) of a support |

Bug check of `niemeier_e6_shift.shift_counts` on A11D7E6 #42 (before the fix: k = 2 stopped with a
non-integer count, k = 1 returned 355 fields instead of 361; after the fix the three sectors equal
`rigid_lattice_census.shift_counts_fast` as dictionaries): scratchpad scripts `bug42.py`,
`diff42.py`, results quoted in the note.
