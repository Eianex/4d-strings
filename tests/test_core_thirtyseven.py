"""Tests for R720-R724 (notes/core-37.md): R623 proved with charge quantisation (glue lemma,
ladder 5/3 + 4m, equality = SU(5)) and refuted without it (standard Z3 orbifold, k_Y = 7/6).

Fast (a few seconds): the Z3 model is built from scratch, the su(6)_1 point is a frozen spectrum."""

from fractions import Fraction as F

import pytest

from strings4d import core_thirtyseven as m


def test_r720_glue_class_and_ladder():
    """The SM quantisation character of (A2 + A1)*/(A2 + A1) = Z3 x Z2 is represented by the
    class (2, 1) only (colour 3bar, su(2) doublet), shortest norm 7/6; hence |Y|^2 = even - 7/6
    and k_Y in {5/3, 17/3, 29/3, ...}."""
    g = m.glue_classes()
    assert g == {"classes": [(2, 1)], "min_norm": [F(7, 6)]}
    assert [m.sm_character(1, 1), m.sm_character(2, 0), m.sm_character(0, 1)] == \
        [F(1, 6), F(1, 3), F(1, 2)]
    assert m.ladder(F(5, 3)) and m.ladder(F(17, 3)) and m.ladder(F(29, 3))
    assert not any(m.ladder(k) for k in (F(7, 6), F(4, 3), F(11, 3), F(44, 3), F(13, 6)))


@pytest.fixture(scope="module")
def z3():
    return m.z3_counterexample()


def test_r721_z3_counterexample(z3):
    """Standard Z3 orbifold of E8 x E8 (E6 x SU(3) x E8; 3 (27, 3) + 27 (27, 1) + 81 (1, 3bar)),
    colour and su(2)_L inside E6 at level 1: all five indices >= 3 at k_Y = 7/6 (attained), with
    Y mixing the SU(3) Cartan and fractional charges on 68 of 111 weights. Anomaly control:
    Tr Y = 0 and Tr (q.h)^3 = 0."""
    assert z3["counts"] == (78, 81, 30)
    assert z3["floor"] == z3["k"] == F(7, 6) and z3["attained"]
    assert z3["index"] == {"Q": 30, "u": 3, "d": 3, "L": 30, "e": 3}
    # the minimiser is fixed only up to the Weyl group of SU(3): compare as a multiset
    assert sorted(z3["su3_component"]) == [F(-1, 4), F(0), F(1, 4)]
    assert z3["fractional_weights"] == 68 and z3["weights"] == 111
    assert z3["tr_y"] == 0 and z3["tr_h3"] == 0


def test_r722_quantised_floor_is_su5(z3):
    """Same model with integer charges on every massless state: floor 5/3 exactly (R720), Y has no
    SU(3) component and is the projection of exactly 6 E8 roots (the leptoquarks of the A4)."""
    assert z3["quant_floor"] == F(5, 3) and z3["quant_attained"]
    y = z3["quant_Y"]
    assert y[0] == y[1] == y[2] and 2 * sum(v * v for v in y) == F(5, 3)
    assert z3["quant_leptoquark_roots"] == 6


def test_r722_su6_point_equality_case():
    """D4 + E7 + E8 at the R621 hypercharge: |Y|^2 = 5/6, Y is the projection of the 6 su(6)
    leptoquark roots (colour triplet, su(2) doublet), and all 403 massless weights have
    SM-quantised charge (hidden-charged ones included)."""
    r = m.su6_equality_case()
    assert r["k"] == F(5, 3) and r["Y2"] == F(5, 6)
    assert r["leptoquark_roots"] == 6
    assert all(abs(a[2]) == 1 for a in r["root_labels"])
    assert r["fractional_weights"] == 0 and r["weights"] == 403


def test_r723_recorded_readings():
    """core-32 sweep: the 10 finished 3-family floors are >= 5/3, the four at 5/3 have colour and
    su(2)_L in one factor; Z6-I census (core-35): unquantised Q + u^c prices >= 5/3 and
    quantised ones >= 17/3."""
    s = m.sweep_check()
    assert s["finished_3fam"] == 10 and s["below_5_3"] == 0 and s["min"] == F(5, 3)
    assert s["at_5_3"] == 4 and s["at_5_3_same_factor"] and s["capped"] == 20
    z = m.z6i_check()
    assert z["Qu_below_5_3"] == 0 and z["quant_min"] == F(17, 3)
    assert "17/3" in z["quant_on_ladder"]
