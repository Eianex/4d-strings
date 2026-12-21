"""Tests for R140–R144 (notes/twistor-link.md). All exact except the crystallographic scan."""

from fractions import Fraction

from strings4d.frame_shapes import is_balanced, order
from strings4d.intrinsic_core import all_powers_massless, key, shapes
from strings4d.twistor_link import (
    all_spinors_pure,
    channel_labels_as_homogeneities,
    crystallographic_orders,
    cubic_vertex_homogeneity_ok,
    euler_phi,
    gl1_measure_weight,
    helicity_from_homogeneity,
    lefschetz_census,
    lefschetz_k3_ok,
    projective_pure_spinor_dim,
    twistor_fits_cauchy_data,
    twistor_string_current_algebra_c,
    uniform_rule_matches_lefschetz,
    vector_is_bispinor,
    z6_phase_exponent,
)

SIX_A = {1: 2, 2: 2, 3: 2, 6: 2}


def test_r140_twistor_dimension_selects_four():
    # Penrose–Rindler (B.65): projective pure spinors of SO(6) form CP^3 (twistor space).
    assert projective_pure_spinor_dim(6) == 3
    assert projective_pure_spinor_dim(8) == 6  # a quadric in CP^7 (SO(8) triality)
    # all Weyl spinors pure  <=>  D + 2 <= 6
    assert [d for d in range(2, 40) if all_spinors_pure(d)] == [2, 3, 4]
    # ADM §1: twistor space no larger than Cauchy data  <=>  (m-2)(m-3) <= 0  <=>  D in {2, 4}
    assert [d for d in range(2, 200) if twistor_fits_cauchy_data(d)] == [2, 4]
    for d in range(2, 200, 2):
        m = (d + 2) // 2
        assert twistor_fits_cauchy_data(d) == ((m - 2) * (m - 3) <= 0)
    # T M = S x S' by dimension only in D = 4
    assert [d for d in range(1, 200) if vector_is_bispinor(d)] == [4]


def test_r141_twistor_string_central_charge():
    # Berkovits hep-th/0402045: on CP^{3|4} the current algebra needs c = 28.
    assert twistor_string_current_algebra_c(4, 4) == 28
    # Calabi–Yau (measure GL(1)-neutral, Witten (4.10)) <=> M = P <=> matter c = 0
    for m in range(1, 9):
        for p in range(0, 9):
            cy = gl1_measure_weight(m, p) == 0
            assert cy == (twistor_string_current_algebra_c(m, p) == 28)
    # spacetime (Z, Y) contributes zero central charge: D is not read off from c here,
    # unlike the light-cone count c_left = 24 = (D - 2) + c_internal.
    assert 2 * 4 - 2 * 4 == 0


def test_r142_z6_in_twistor_cstar():
    # Penrose–Rindler (6.10.25): homogeneity -q-2 <-> helicity q/2.
    assert helicity_from_homogeneity(-2) == 0
    assert helicity_from_homogeneity(-4) == 1
    assert helicity_from_homogeneity(0) == -1
    for n in range(-12, 13):
        h = helicity_from_homogeneity(n)
        # the Z_2 part of Z_6 (t^3 = -1) is the spin-statistics sign (-1)^{2h}
        assert (-1) ** (z6_phase_exponent(n) % 2) == (-1) ** int(2 * h)
        assert (2 * h).denominator == 1


def test_r143_k3_lefschetz_equals_all_powers_massless():
    census = lefschetz_census()
    got = sorted(key(s) for s in census)
    assert got == sorted(
        key(s) for s in ({1: 8, 2: 8}, {1: 6, 3: 6}, {1: 4, 2: 2, 4: 4}, SIX_A)
    )
    assert all(is_balanced(s) for s in census)
    # Lefschetz-on-K3  <=>  "P1 for every power" (R121) on all 2,3-smooth shapes whose
    # order is crystallographic; the only extra all-powers shape has order 8.
    p_all = {key(s) for s in shapes() if order(s) > 1 and all_powers_massless(s)}
    assert p_all - set(got) == {key({1: 2, 2: 1, 4: 1, 8: 2})}
    # with 6 | N only 6A survives, and its fixed-point count is 2 because |1 - zeta_6| = 1
    assert [key(s) for s in census if order(s) % 6 == 0] == [key(SIX_A)]
    assert lefschetz_k3_ok(SIX_A)
    # rule R001 (m = 24/sigma(N)) is the holomorphic Lefschetz count exactly for N = 2, 3, 6
    assert [n for n in (2, 3, 4, 6) if uniform_rule_matches_lefschetz(n)] == [2, 3, 6]


def test_r143_crystallographic_orders():
    orders = crystallographic_orders(400)
    assert orders == [1, 2, 3, 4, 6]
    assert orders == [n for n in range(1, 401) if euler_phi(n) <= 2]


def test_r144_cubic_vertex_cannot_carry_channel_labels():
    # Bosonic CP^3: Omega has weight 4; super CP^{3|4}: weight 0 (Calabi–Yau).
    assert all(not ok for _, _, ok in channel_labels_as_homogeneities())
    # gluon vertex b a a on CP^3: homogeneities (-4, 0, 0) + 4 = 0 is allowed
    assert cubic_vertex_homogeneity_ok((-4, 0, 0), 4)
    assert sum(helicity_from_homogeneity(n) for n in (-4, 0, 0)) == Fraction(-1)
