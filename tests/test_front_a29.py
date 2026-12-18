"""Tests for notes/front-a-29.md (R2240-R2247). The fast ones build the two 3-cycle models of
N(E6^4) (about a minute). STRINGS4D_SLOW=1 adds the exact SL(2, Z) engine on the outer model
(F4 level 3, ~4 min) and on the inner shifted model (SU(6) x SU(2) level 3, 3 net families,
~2 min) and one more shift class (~1 min)."""
import os
from fractions import Fraction as Fr

import pytest
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_a29 as P

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")


@pytest.fixture(scope="module")
def inner():
    return P.exact_cycle_model("inner")


@pytest.fixture(scope="module")
def outer():
    return P.exact_cycle_model("outer")


# ---------------------------------------------------------------- R2240


def test_r2240_tetracode_signs_and_shapes():
    assert P.glue_signs() == [(1, -1, -1, 1), (-1, 1, 1, -1)]
    assert len(P.weyl_e6()) == 51840
    plus, minus = P.shape_1422(1), P.shape_1422(-1)
    assert (len(plus), len(minus)) == (270, 45)
    assert len(P.fixed_roots(plus[0])) == 12          # A3: class 2A1
    assert len(P.fixed_roots(minus[0])) == 24         # D4: -w(4A1)


@pytest.mark.parametrize("case", ["inner", "outer"])
def test_r2240_element_has_the_6a_shape(case):
    e, ku, kw, _ = P.cycle_element(case)
    assert P.char_poly_6a(e)
    assert P.left_angles(e) == tuple(sorted(fa.LEECH_LEFT_ANGLES))
    assert ku * e == ku and kw * e == kw
    assert e ** 6 == sp.eye(24) and e ** 3 != sp.eye(24) and e ** 2 != sp.eye(24)


# ---------------------------------------------------------------- R2241


def test_r2241_colour_is_glued(inner, outer):
    for case, orb in (("inner", inner), ("outer", outer)):
        _, _, _, c = P.cycle_element(case)
        res = {(r["orthogonal_summand"], r["c3_in_projection"])
               for r in (P.colour_glue_test(orb, case, a, b) for a, b in P.colour_pairs(c))}
        assert res == {(False, True)}
    assert P.summary_counts(inner)[1] == (6, (6, 0), 432)
    assert P.summary_counts(outer)[1] == (6, (6, 0), 972)


# ---------------------------------------------------------------- R2242 / R2243


def test_r2242_lepowsky_obstruction(inner, outer):
    assert P.lift_obstruction(outer)[0] == [0] * 6
    assert any(P.lift_obstruction(inner)[0])
    ch = P.lift_characters(inner)
    assert not any(ch[1]) and not any(ch[3]) and any(ch[2]) and any(ch[6])
    assert not any(v for vals in P.lift_characters(outer).values() for v in vals)


def test_r2243_level_matching_scan(inner):
    out = P.level_matching_scan(inner)
    assert (out["classes"], out["linear"], out["both"]) == (46656, 46656, 11664)
    assert P.GOOD_MU in out["good"]


# ---------------------------------------------------------------- slow: exact engine


@SLOW
def test_r2242_outer_is_f4_level_3(outer):
    assert outer.closure_defect() < 1e-9
    spec = fa.spectrum(outer)
    assert fa.supersymmetries(outer, spec) == 1
    assert fa.tachyons(outer) == 0
    assert all(t[1] == 0 for t in fa.sector_table(outer, spec).values())
    norms = P.gauge_norm_counts(outer, spec)
    assert norms[(Fr(2, 3), 1)] == 24 and norms[(Fr(1, 3), 1)] == 24     # F4: long, short
    assert norms[(2, 1)] == 6 and norms[(0, 0)] == 6                     # SU(3)_1 hidden; Cartan
    assert sum(norms.values()) == 60


@pytest.fixture(scope="module")
def inner_spec():
    orb = P.inner_model()
    return orb, fa.spectrum(orb)


@SLOW
def test_r2244_inner_shifted_model(inner_spec):
    orb, spec = inner_spec
    assert orb.closure_defect() < 1e-9
    assert fa.supersymmetries(orb, spec) == 1
    assert fa.tachyons(orb) == 0
    assert fa.sector_table(orb, spec) == {0: (175, 1, 42), 1: (0, 0, 0), 2: (45, 45, 0),
                                          3: (40, 8, 0), 4: (36, 36, 0), 5: (72, 72, 0)}
    norms = P.gauge_norm_counts(orb, spec)
    assert norms == {(0, 0): 6, (0, 1): 4, (Fr(1, 2), 1): 16, (Fr(1, 3), 1): 12,
                     (Fr(2, 3), 1): 4}


@SLOW
def test_r2245_three_net_families(inner_spec):
    orb, spec = inner_spec
    fam = P.family_reading(orb, spec)
    assert fam["counts"] == {"15bar": 3, "(6bar,2)": 3, "6": 12}
    assert fam["su6_anomaly"] == 0
    assert (fam["net_10bar"], fam["net_5"]) == (3, 3)
    cub, lin = fa.anomaly_tensors(fa.weyl_fermions(spec))
    assert all(0 in k for k in cub) and set(lin) == {0}      # one anomalous (hidden) U(1)


@SLOW
def test_r2246_untwisted_adjoint(inner_spec):
    orb, spec = inner_spec
    adj = P.adjoint_count(orb, spec)
    assert (32, 6) in adj.values()                  # (35, 1) + (1, 3): 32 roots + 6 neutral


@SLOW
def test_r2247_second_shift_class_is_vector_like(inner):
    o = P.shifted(inner, (4, 1, 5, 0, 2, 2))
    assert o.closure_defect() < 1e-9
    spec = fa.spectrum(o)
    assert fa.supersymmetries(o, spec) == 1
    table = fa.sector_table(o, spec)
    assert table[0][2] == 50 and all(t[1] == 0 for t in table.values())
