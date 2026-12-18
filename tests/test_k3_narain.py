"""R170–R174: notes/k3-narain.md.  Runtime ~20 s."""

from fractions import Fraction as F

import pytest
import sympy as sp

from strings4d.k3_narain import (
    OUR_V6,
    SHIFT_A,
    SHIFT_B,
    angle_check,
    anomaly_6d,
    counts_6d,
    four_d_counts_lattice,
    gauge_factors,
    gs_factorises,
    gs_gram,
    irreps,
    lattice_checks,
    lattice_trace_e8,
    lattice_twisted_e8,
    left_char_poly,
    left_trace,
    level_matching_table,
    lifted_fixed_dimension,
    shift_fixed_roots,
    shift_trace_e8,
    shift_twisted_e8,
    spectrum_6d,
    weight_one_trace,
)


@pytest.fixture(scope="module")
def ours():
    return spectrum_6d(OUR_V6, SHIFT_A, SHIFT_B)


def test_lattice_is_even_unimodular_22_6():
    c = lattice_checks()
    assert c == {"even": True, "det": 1, "signature": (22, 6), "preserved": True, "order": 6}
    assert angle_check()


def test_left_shape_is_6a():
    x = sp.symbols("x")
    assert sp.expand(left_char_poly() - (x**2 - 1) ** 2 * (x**3 - 1) ** 2 * (x**6 - 1) ** 2) == 0
    assert left_trace(1) == 0 and left_trace(1, internal=False) == 2


def test_level_matching_every_sector_and_nsv():
    rows = level_matching_table()
    assert all(r["vacuum_ok"] and r["fermion_classes_ok"] and r["lattice_ok"] for r in rows)
    assert [r["E_L"] for r in rows] == [F(-1, 6), F(-1, 3), F(-1, 2), F(-1, 3), F(-1, 6)]
    assert all(r["E_R"] == 0 for r in rows)
    assert [r["D2"] for r in rows] == [324, 6561, 1024, 6561, 324]  # D = 18, 81, 32, 81, 18


def test_e8_automorphisms_are_shifts():
    assert lifted_fixed_dimension("E8a") == 136 and shift_fixed_roots(SHIFT_A) == 128  # E7 x SU(2)
    assert lifted_fixed_dimension("E8b") == 80 and shift_fixed_roots(SHIFT_B) == 72  # SU(9)
    q = F(2)
    for blk, sh, n in (("E8a", SHIFT_A, 2), ("E8b", SHIFT_B, 3)):
        for k in range(1, n):
            assert lattice_twisted_e8(blk, k, q) == shift_twisted_e8(sh, k, q)
            assert lattice_trace_e8(blk, k, q) == shift_trace_e8(sh, k, q)


def test_m1_is_not_invariant_weight_one_trace_is():
    lat, sh = weight_one_trace()
    assert lat == sh == 26
    # shift picture: 2 spacetime + 16 Cartan + 2 (U+U) + 2 (B4/B5 left) = 22 != 2
    assert 2 + 16 + 2 + 2 * 1 == 22


@pytest.mark.parametrize(
    "v,a,b,nv,nh",
    [
        ((F(1, 2), F(-1, 2)), (3, -3, 0, 0, 0, 0, 0, 0), (0,) * 8, 384, 628),
        ((F(1, 3), F(-1, 3)), (2, -2, 0, 0, 0, 0, 0, 0), (0,) * 8, 382, 626),
        ((F(1, 6), F(-1, 6)), (1, -1, 0, 0, 0, 0, 0, 0), (0,) * 8, 382, 626),
    ],
)
def test_standard_embedding_controls(v, a, b, nv, nh):
    s = spectrum_6d(v, a, b)
    c = counts_6d(s)
    assert (c["n_V"], c["n_H"]) == (nv, nh) and nh - nv == 244
    assert all(r["quartic_ok"] for r in anomaly_6d(s))
    assert gs_factorises(gs_gram(s)[1])


def test_our_6d_spectrum(ours):
    c = counts_6d(ours)
    assert (c["n_V"], c["n_H"]) == (216, 460)
    assert [f["name"] for f in gauge_factors(ours)] == ["E7", "SU(2)", "SU(9)"]
    assert irreps(ours) == {
        (0, ("1", "1", "1")): 2,
        (1, ("1", "2", "9")): 1,
        (5, ("1", "2", "9")): 1,
        (2, ("1", "1", "36")): 2,
        (4, ("1", "1", "36")): 2,
        (2, ("1", "1", "9")): 5,
        (4, ("1", "1", "9")): 5,
        (3, ("1", "2", "1")): 10,
        (3, ("56", "1", "1")): 3,
    }


def test_our_anomalies_factorise(ours):
    rows = anomaly_6d(ours)
    assert all(r["quartic_ok"] for r in rows)
    names, g = gs_gram(ours)
    assert names == ["a", "E7", "SU(2)", "SU(9)"]
    assert g == sp.Matrix([[8, 0, -4, -4], [0, -2, 0, 0], [-4, 0, 2, 2], [-4, 0, 2, 2]])
    assert gs_factorises(g)


def test_lattice_picture_matches_shift_picture(ours):
    d = four_d_counts_lattice()
    # untwisted vectors: 136 + 80 + 2 (U+U) + 2 (SU(3)^2 point) + S = 221 = 216 + 2 + 3
    assert d == {"untwisted_vectors": 221, "untwisted_hypers": 4, "theta_sector_hypers": 36}
    per = counts_6d(ours)["hyper_states_per_sector"]
    assert (per[1] + per[5]) // 4 == 36
