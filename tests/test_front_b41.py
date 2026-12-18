"""Tests for notes/front-b-41.md (R2020-R2027): shared triality, forced B - L and Y, and equal
levels from the 3^3 pattern alone, checked on the abstract configuration and on the five D_1 = 3
models (Leech, M24 on N(A1^24), N(D4^6), N(A2^12) in both classes).
Fast tests: about 2 min (lattice level for all five models, one engine run on N(D4^6)).
Slow tests (STRINGS4D_SLOW=1): all 8 chiral cosets of every model at lattice level and the engine
on the M24, N(A2^12) and Leech models (about 5 min; passed 2026-12-18)."""
import os
from collections import Counter
from fractions import Fraction as Fr

import pytest
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25
from strings4d import front_b40 as f40
from strings4d import front_b41 as f

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"
UNIT = [sp.Matrix([[int(i == j) for j in range(6)]]) for i in range(6)]


@pytest.fixture(scope="module")
def models():
    return f.models()


def _check_lines(ln: f.Lines):
    assert ln.is_pattern()
    assert ln.line_gram_dets() == [sp.Rational(1, 12)] * 3          # A2 with roots of norm 1/3
    assert ln.root_lattice_index() == 1                              # I* = R1 + R2 + R3
    assert all(ln.triality(q) == (1, 1, 1) for q in ln.fam)
    assert all(ln.triality(e) == (0, 0, 0) for e in UNIT)           # I* has triality 0


# ---------------------------------------------------------------- R2020: I* = R, I = A2(2)^3

def test_r2020_line_lattice_in_all_five_models(models):
    from strings4d import z6ii_chirality as zc
    assert len(models) == 5
    for m in models.values():
        assert zc.invariant_basis(m, 1)[1].det() == 1728             # D_1 = 3
        a = next(iter(f25.chiral_shifts(m).values()))
        _check_lines(f.model_lines(m, a))


def test_r2020_determinant_count():
    # det of an A2 with roots of norm 1/3 is 3 / 36 = 1/12; three lines: 1/1728 = 1 / det I
    g = sp.Matrix([[2, -1], [-1, 2]]) / 6
    assert g.det() == sp.Rational(1, 12) and g.det() ** 3 * 1728 == 1
    # I = R* is A2(2)^3: the dual of A2(1/6) is A2*(6), and A2*(3) = A2 (min norm 2, det 3)
    dual = g.inv()
    assert dual.det() == 12 and min(dual[0, 0], dual[1, 1]) == 4


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_r2020_all_chiral_cosets(models):
    for m in models.values():
        shifts = f25.chiral_shifts(m)
        assert len(shifts) == 8
        for a in shifts.values():
            _check_lines(f.model_lines(m, a))


# ---------------------------------------------------------------- R2021: shared triality

def test_r2021_engine_trialities_d4_6(models):
    m = models["N(D4^6)"]
    a = next(iter(f25.chiral_shifts(m).values()))
    orb = f25.orbifold(m, a, "Z6-II")
    tri = f.engine_trialities(orb, fa.spectrum(orb))
    assert tri == {k: {(k % 3,) * 3} for k in range(6)}


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_r2021_engine_trialities_m24_a2_leech(models):
    for name in ("M24 on N(A1^24)", "N(A2^12) D_L = 1", "Leech"):
        m = models[name]
        a = next(iter(f25.chiral_shifts(m).values()))
        orb = f25.orbifold(m, a, "Z6-II")
        tri = f.engine_trialities(orb, fa.spectrum(orb))
        for k, s in tri.items():
            assert s <= {(k % 3,) * 3}, (name, k, s)
        assert tri[0] and tri[1] and tri[3] and tri[5]


def test_r2021_charge_quantisation_by_sector():
    r = f.Reading()
    # integral on I* = R, fractional part k Z(h) in sector k
    assert r.fractional_parts(colour=False) == {"BL": ({0}, 0), "Q": ({0}, 0)}
    assert r.fractional_parts(colour=True) == {"BL": ({0}, sp.Rational(1, 3)),
                                               "Q": ({0}, sp.Rational(2, 3))}


# ---------------------------------------------------------------- R2022: forced B - L and Y

@pytest.mark.parametrize("scale", [1, 7, sp.Symbol("lam", positive=True)])
@pytest.mark.parametrize("colour", [False, True])
def test_r2022_bl_and_y_unique(scale, colour):
    r = f.Reading(scale)
    bl, y = r.solve_bl(colour), r.solve_y(colour)
    assert len(bl) == 1 and sp.simplify(bl[0] - r.closed_form_vector(r.bl(colour))).is_zero_matrix
    assert len(y) == 1 and sp.simplify(y[0] - r.closed_form_vector(r.y(colour))).is_zero_matrix


def test_r2022_lepton_reading_charges():
    r = f.Reading()
    assert len(r.solve_bl(False, with_bidoublet=True)) == 1          # bidoublet = 0 is automatic
    assert r.family_charges(False) == Counter({
        ((2, 1), -1, 0): 3, ((2, 1), -1, -1): 3, ((1, 2), 1, 1): 3, ((1, 2), 1, 0): 3,
        ((2, 2), 0, 1): 3, ((2, 2), 0, 0): 6, ((2, 2), 0, -1): 3, ((1, 1), 0, 0): 3})


def test_r2022_colour_reading_charges():
    r = f.Reading()
    t = sp.Rational
    assert r.family_charges(True) == Counter({
        ((2, 1), t(1, 3), t(2, 3)): 3, ((2, 1), t(1, 3), t(-1, 3)): 3,       # Q_L
        ((1, 2), t(1, 3), t(2, 3)): 3, ((1, 2), t(1, 3), t(-1, 3)): 3,       # (u, d) doublet
        ((2, 2), t(-2, 3), t(2, 3)): 3, ((2, 2), t(-2, 3), t(-1, 3)): 6,
        ((2, 2), t(-2, 3), t(-4, 3)): 3,                     # (3,2)_1/6 + (3,2)_-5/6
        ((1, 1), t(4, 3), t(2, 3)): 3})                                       # u-like singlet


# ---------------------------------------------------------------- R2023: equal levels

@pytest.mark.parametrize("colour", [False, True])
def test_r2023_levels_and_ratio(colour):
    lam = sp.Symbol("lam", positive=True)
    r = f.Reading(lam)
    k2 = r.level(lambda q: r.t3(0, q))
    ky = r.level(r.y(colour))
    assert sp.simplify(ky / k2) == sp.Rational(5, 3)                 # any scale of the lines
    assert sp.simplify(k2 / (k2 + ky)) == sp.Rational(3, 8)
    r1 = f.Reading()
    assert (r1.level(lambda q: r1.t3(0, q)), r1.level(r1.y(colour)),
            r1.level(r1.bl(colour)), r1.level(lambda q: r1.t(0, q))) == (6, 10, 16, 72)


def test_r2023_every_family_root_has_level_six():
    assert f40.admissible_roots() == Counter({1: 18})               # only one-line roots act
    gram = f.config_gram()
    norms = {f.dot(f.line_root(i, a, b), f.line_root(i, a, b), gram)
             for i in range(3) for a in range(3) for b in range(3) if a != b}
    assert norms == {sp.Rational(1, 3)}
    assert f.level_from_norm(Fr(1, 3)) == 6                          # k_3 = k_2 = 6
    assert [f.level_from_norm(Fr(2, ell)) for ell in (1, 2, 3, 6)] == [1, 2, 3, 6]


# ---------------------------------------------------------------- R2024: couplings

def test_r2024_one_loop_running():
    a1, a2, a3 = f.alpha_inv_mz()
    assert abs(a1 - 59.02) < 0.01 and abs(a2 - 29.58) < 0.01 and abs(a3 - 8.47) < 0.01
    mu12, _ = f.meeting(0, 1, f.B_SM)
    mu23, _ = f.meeting(1, 2, f.B_SM)
    assert 9e12 < mu12 < 1.2e13 and 9e16 < mu23 < 1.1e17            # SM: no single point
    assert abs(f.predicted_alpha_s(f.B_SM) - 0.071) < 0.002
    mu, ainv = f.meeting(0, 1, f.B_MSSM)
    assert 1.9e16 < mu < 2.2e16 and abs(ainv - 24.33) < 0.01
    assert abs(f.predicted_alpha_s(f.B_MSSM) - 0.117) < 0.001
    s6, s1 = f.string_side(ainv, 6), f.string_side(ainv, 1)
    assert abs(s6["alpha_string"] - 0.247) < 0.001 and abs(s6["g_string"] - 1.76) < 0.01
    assert 9.2e17 < s6["M_string"] < 9.4e17 and 3.7e17 < s1["M_string"] < 3.9e17
    assert abs(s6["M_string"] / s1["M_string"] - 6 ** 0.5) < 1e-9
    assert f.extra_generations_landau(f.B_MSSM) == 2 and f.extra_generations_landau(f.B_SM) == 5


def test_r2024_massless_representations_at_level_six():
    assert f.allowed_su2(1) == [0, Fr(1, 2)] and f.allowed_su3(1) == ["1", "3"]
    assert f.allowed_su2(6) == [0, Fr(1, 2), 1, Fr(3, 2), 2]
    assert f.allowed_su3(6) == ["1", "3", "6", "8", "10", "15", "24", "27"]
    assert f.conformal_weight(f.casimir_su3(1, 0), 6, 3) == Fr(4, 27)
    assert f.conformal_weight(f.casimir_su2(Fr(3, 2)), 6, 2) == Fr(15, 32)   # M24 quartets


# ---------------------------------------------------------------- R2025: abelian models

def test_r2025_abelian_models_have_54_equivalent_frames(models):
    for name in ("N(D4^6)", "N(A2^12) D_L = 1", "Leech"):
        m = models[name]
        a = next(iter(f25.chiral_shifts(m).values()))
        ln = f.model_lines(m, a)
        frames = ln.lepton_frames()
        assert len(frames) == 54
        bls = set()
        for fr in frames:
            ch = ln.frame_charges(fr)
            assert ln.integral_on_cosets(ch["BL"]) and ln.integral_on_cosets(ch["Q"])
            assert tuple(sp.nsimplify(ln.level(ch[k])) for k in ("T3L", "T3R", "BL", "Y")) == \
                (6, 6, 16, 10)
            bls.add(tuple(sp.nsimplify(ch["BL"](e)) for e in UNIT))
        assert len(bls) == 54                                        # no frame is singled out
