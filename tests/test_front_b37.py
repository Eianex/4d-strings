"""Tests for notes/front-b-37.md (R1840-R1845): fixed-point families can carry non-abelian charge
(N(A1^24) with M24 6A), the orbit-norm ladder, the minuscule lemma and the umbral census.
Fast tests take about 2 min in all (one exact-engine run of about 40 s); the slow ones
(STRINGS4D_SLOW=1) run the engine on all 8 chiral cosets of the A1^24 model and on N(A2^12)."""
import json
import os
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import pytest
import sympy as sp

from strings4d import front_b25 as f25
from strings4d import front_b36 as f36
from strings4d import front_b37 as f

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"
DATA = Path(__file__).parent / "data"


# ---------------------------------------------------------------- R1840: orbit-norm ladder

def test_r1840_orbit_norm_ladder_matches_the_twisted_norm_ladder():
    assert [f.orbit_norm(n) for n in (1, 2, 3, 6)] == [2, 1, Fr(2, 3), Fr(1, 3)]
    # the same numbers as the chiral-charge norms of the sectors 0, 3, 2, 1 (R1801)
    assert {f.orbit_norm(n) for n in (1, 2, 3, 6)} == {max(f36.ladder(k)) for k in range(4)}


def test_r1840_roots_of_the_m24_model_have_c2_two_over_l():
    norms = f.root_orbit_norms(f.a1_model())
    assert norms == Counter({(6, Fr(1, 3)): 24, (2, Fr(1)): 8})
    assert all(c2 == f.orbit_norm(n) for n, c2 in norms)


# ---------------------------------------------------------------- R1841: minuscule lemma

def test_r1841_weight_two_needs_c2_one_third():
    assert f.weight_bound(Fr(1, 3)) == pytest.approx(2)
    assert all(f.weight_bound(c2) < 2 for c2 in (Fr(1, 2), Fr(2, 3), Fr(1), Fr(4, 3)))
    # weight 1 needs |q.c| = c^2 / 2 <= sqrt(c^2 / 3): c^2 <= 4/3 (R1803)
    assert f.weight_bound(Fr(4, 3)) == pytest.approx(1)


def test_r1841_hamming_differences_have_the_ladder_norms():
    # 27 charges u1 + u2 + u3, ui one of the three weights e1, e2, -e1 - e2 of a line with Gram
    # (1/9) [[1, -1/2], [-1/2, 1]] (minimal weights of A2* scaled to norm 1/9; the R1422 pattern)
    g = sp.Matrix([[2, -1], [-1, 2]]) / 18
    gram = sp.diag(g, g, g)
    w = [(1, 0), (0, 1), (-1, -1)]
    fam = [sp.Matrix([[*a, *b, *c]]) for a in w for b in w for c in w]
    assert {(q * gram * q.T)[0] for q in fam} == {sp.Rational(1, 3)}
    diffs = {((q - p) * gram * (q - p).T)[0]: sum(1 for i in range(3) if q[2 * i:2 * i + 2]
                                                  != p[2 * i:2 * i + 2])
             for q in fam for p in fam if p != q}
    # a root acting on families changes 1, 2 or 3 lines: c^2 = 1/3, 2/3, 1 = 2/6, 2/3, 2/2
    assert diffs == {sp.Rational(1, 3): 1, sp.Rational(2, 3): 2, 1: 3}


def test_r1841_families_of_both_umbral_models_are_hamming_333():
    from strings4d import z6ii_chirality as zc
    for m in (f.a1_model(), f.a2_model(0)):
        a = next(iter(f25.chiral_shifts(m).values()))
        charges = zc.g_sector_charges(m, a)
        assert len(charges) == 27 and zc.is_hamming_333(m, charges)


# ---------------------------------------------------------------- R1842: umbral classification

def test_r1842_m24_elements_and_frame_solutions():
    assert f.preserves_code("A1^24", f.M24_6A) and f.preserves_code("A1^24", f.M24_3A)
    assert f.cycle_shape(f.M24_6A) == (1, 1, 2, 2, 3, 3, 6, 6)
    assert f.cycle_shape(f.M24_3A) == (1,) * 6 + (3,) * 6
    assert f.is_six_a(f.a1_element(f.M24_6A))
    sols = f.frame_solutions(f.M24_SHAPES, f.MONODROMY_A1)
    assert [s for s, _ in sols] == [(1,) * 6 + (3,) * 6, (1, 1, 2, 2, 3, 3, 6, 6)]
    assert sols[1][1] == ((1, ("+", "+")), (2, ("+", "+")), (3, ("+", "+")), (6, ("+", "+")))
    a2 = Counter(s for s, _ in f.frame_solutions(f.M12_SHAPES, f.MONODROMY_A2))
    assert a2 == Counter({(1,) * 3 + (3,) * 3: 16, (1,) * 12: 9, (1,) * 4 + (2,) * 4: 1,
                          (1, 2, 3, 6): 1})


def test_r1842_m24_6a_has_four_d1_three_planes_all_with_h1():
    from strings4d.niemeier_completion import GluedModelNiemeier
    w = f.a1_element(f.M24_6A)
    det_s, cnt, reps = f.a2_2_planes("A1^24", w)
    assert det_s == 1296                                   # D_L = 1
    assert cnt == Counter({15552: 32, 3888: 16, 1728: 4, 432: 2})
    assert f.d1_from_det_i(1728) == 3
    assert all(GluedModelNiemeier("A1^24", u, v, w).g_cubed_even() for u, v in reps[1728])
    assert all(f.h1_holds("A1^24", u, v, w) for u, v in reps[1728])
    # the fast H1 agrees with the model's own check, also where H1 fails (signed 3A element)
    cyc = f.cycles(f.M24_3A)
    signs = [1] * 24
    ones = [c[0] for c in cyc if len(c) == 1][:2]
    threes = [c[0] for c in cyc if len(c) == 3][:2]
    for i in ones + threes:
        signs[i] = -1
    w3 = f.a1_element(f.M24_3A, signs)
    for planes in f.a2_2_planes("A1^24", w3)[2].values():
        u, v = planes[0]
        assert f.h1_holds("A1^24", u, v, w3) == GluedModelNiemeier("A1^24", u, v, w3).g_cubed_even()


def test_r1842_a2_element_has_twelve_d1_three_planes():
    w = f.a2_element(f.A2_1424)
    assert f.is_six_a(w)
    det_s, cnt, _ = f.a2_2_planes("A2^12", w)
    assert det_s == 1296 and cnt == Counter({1728: 12, 108: 2})


def test_r1842_census_summary():
    data = json.loads((DATA / "front_b37_umbral_census.json").read_text())
    a1 = data["A1^24"]
    six_a = a1[0]
    assert six_a["element"] == "M24 6A" and six_a["d1_three_planes"] == six_a["d1_three_h1"] == 4
    signed = a1[1:]
    assert len(signed) == 225
    # octad flip sets (15): D_L = 2, no D_1 = 3 plane; the others: D_1 = 3 planes, none with H1
    assert all(r["det_S"] == 324 and r["d1_three_planes"] == 0 for r in signed if r["octad"])
    assert sum(r["octad"] for r in signed) == 15
    assert all(r["d1_three_h1"] == 0 for r in signed)
    a2 = data["A2^12"]
    rows = Counter((tuple(r["shape"]), r["det_S"], r["d1_three_planes"], r["d1_three_h1"])
                   for r in a2)
    # only 1^4 2^4 has D_1 = 3 planes, all with H1: D_L = 1 (12 planes) or D_L = 3 (384 planes)
    assert rows == Counter({((1,) * 4 + (2,) * 4, 1296, 12, 12): 24,
                            ((1,) * 4 + (2,) * 4, 144, 384, 384): 12,
                            ((1,) * 3 + (3,) * 3, 1296, 0, 0): 9,
                            ((1, 2, 3, 6), 1296, 0, 0): 1})


# ---------------------------------------------------------------- R1843: the M24 model

@pytest.fixture(scope="module")
def m24():
    m = f.a1_model()
    shifts = f25.chiral_shifts(m)
    return m, shifts


def test_r1843_m24_model_families_are_su2_doublets(m24):
    m, shifts = m24
    assert len(shifts) == 8
    s = f.engine_summary(m, next(iter(shifts.values())))
    assert s["vectors"] == {0: 10} and s["neutral"] == 6
    assert s["root_norms"] == Counter({Fr(1, 3): 4})            # SU(2) x SU(2) at level 6
    # net 3 per charge, all at the fixed points of the 1/6 sector
    assert s["profile"] == Counter({(0, 3, 0, 0, 3): 27})
    assert s["anomaly_free"] and s["tachyons"] == 0 and s["susy"] == 1
    assert s["moves"] == 36
    assert all(x in (-1, 0, 1) for wv in s["weights"] for x in wv)   # minuscule
    assert f.su2_multiplets(s["weights"]) == Counter({2: 3, 1: 6, 0: 3})  # 3 x (2 + 1) x (2 + 1)


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_r1843_all_eight_chiral_cosets(m24):
    m, shifts = m24
    for a in shifts.values():
        s = f.engine_summary(m, a)
        assert s["root_norms"] == Counter({Fr(1, 3): 4}) and s["susy"] == 1
        assert s["anomaly_free"] and s["tachyons"] == 0
        assert f.su2_multiplets(s["weights"]) == Counter({2: 3, 1: 6, 0: 3})


# ---------------------------------------------------------------- R1844: N(A2^12)

@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_r1844_a2_model_is_abelian():
    m = f.a2_model(0)
    assert m.g_cubed_even()
    a = next(iter(f25.chiral_shifts(m).values()))
    s = f.engine_summary(m, a)
    assert s["vectors"] == {0: 14} and s["root_norms"] == Counter() and s["moves"] == 0
    assert s["profile"] == Counter({(0, 3, 0, 0, 3): 27}) and s["susy"] == 1
    assert f.root_orbit_norms(m)[(2, Fr(1))] == 24   # c^2 = 1 roots die


def test_r1844_a2_dl3_class_keeps_c2_one_roots_before_projection():
    m = f.a2_dl3_model()
    assert f.is_six_a(m.element) and m.g_cubed_even()
    assert f.fixed_lattice("A2^12", m.element)[1].shape == (8, 8)
    from strings4d import z6ii_chirality as zc
    assert zc.invariant_basis(m, 1)[1].det() == 1728                 # D_1 = 3
    assert sp.Matrix(f.fixed_lattice("A2^12", m.element)[1].tolist()).det() == 144   # D_L = 3
    assert f.root_orbit_norms(m) == Counter({(2, Fr(1)): 8, (3, Fr(0)): 12, (6, Fr(0)): 24})


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_r1844_a2_dl3_model_is_abelian():
    m = f.a2_dl3_model()
    shifts = f25.chiral_shifts(m)
    assert len(shifts) == 8
    s = f.engine_summary(m, next(iter(shifts.values())))
    assert s["vectors"] == {0: 14} and s["root_norms"] == Counter() and s["moves"] == 0
    assert s["profile"] == Counter({(0, 3, 0, 0, 3): 27}) and s["susy"] == 1
