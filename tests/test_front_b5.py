"""Fast tests for notes/front-b-5.md (R1240-R1246). Runtime about 5 s (sympy charpolys)."""

from fractions import Fraction as F

from strings4d.front_b5 import (
    E8,
    LEF,
    cycles_vs_families,
    det,
    e8_order_three,
    family_sectors,
    fibration_euler,
    identity,
    invariant_lattice,
    is_isometry,
    k3_lattice_with_twin,
    matpow,
    mordell_weil_check,
    mukai_and_narain,
    nsv_conditions,
    rational_class,
    special_fibre_euler,
    stringy_euler,
    traces,
    transcendental_part,
    translation_trace,
    u2_with_rotation,
    z3_multiplicities,
)


def test_integral_model_is_an_isometry_of_the_k3_lattice():
    """R1240: U + U^2 + E8(-1)^2 is even unimodular of signature (3, 19); sigma has order 6."""
    g2, rot = u2_with_rotation()
    assert det(g2) == 1 and is_isometry(g2, rot) and matpow(rot, 3) == identity(4)
    assert invariant_lattice(g2, rot, 1)["rank"] == 0  # R has no fixed vectors
    g = e8_order_three()
    assert is_isometry(E8, g) and matpow(g, 3) == identity(8)
    assert invariant_lattice(E8, g, 1)["rank"] == 4 and invariant_lattice(E8, g, 1)["disc"] == 9
    gram, sig, _ = k3_lattice_with_twin()
    assert det(gram) == -1 and all(gram[i][i] % 2 == 0 for i in range(22))
    assert invariant_lattice(gram, identity(22), 1)["signature"] == (3, 19)
    assert is_isometry(gram, sig) and matpow(sig, 6) == identity(22)
    assert matpow(sig, 3) != identity(22)


def test_integral_model_has_the_twin_class_and_lattices():
    """R1240: traces of 6A on H*, rational class (8, 4, 4, 2), and the invariant lattices of
    sigma, sigma^2, sigma^3 are those of the elliptic surface: U + A2(-2)^2 (disc 144),
    U + A2(-1)^4 (disc 3^4), U^3 + E8(-2) (disc 2^8); T has rank 8, signature (2, 6), disc 144."""
    gram, sig = mukai_and_narain()["mukai"]
    assert traces(sig) == [24, 2, 6, 8, 6, 2]
    assert rational_class(sig) == {"trivial": 8, "sign": 4, "rho3": 4, "rho6": 2}
    g2, s2, _ = k3_lattice_with_twin()
    want = {1: (6, 144, (1, 5)), 2: (10, 81, (1, 9)), 3: (14, 256, (3, 11))}
    for k, (rk, disc, sgn) in want.items():
        inv = invariant_lattice(g2, s2, k)
        assert (inv["rank"], inv["disc"], inv["signature"]) == (rk, disc, sgn)
    assert transcendental_part(g2, s2) == {
        "rank_T": 8, "disc_T": 144, "positive_T": 2, "rank_NS": 14, "disc_NS": 144}


def test_mordell_weil_lattice_matches_the_model():
    """R1241: two Z[zeta6]-orbits of sections, heights 4/3, mutually orthogonal: MWL = A2*(2)^2,
    det 16/9, so |disc NS| = 3^4 * 16/9 = 144 = |disc T| of the model."""
    mw = mordell_weil_check(seed=1)
    assert mw["residual"] < 1e-40
    assert mw["gram"] == [[F(4, 3), F(2, 3), 0, 0], [F(2, 3), F(4, 3), 0, 0],
                          [0, 0, F(4, 3), F(2, 3)], [0, 0, F(2, 3), F(4, 3)]]
    assert mw["minus_check"] == F(-4, 3)
    assert 81 * F(str(mw["det"])) == 144


def test_asymmetric_orbifold_nsv_conditions():
    """R1242: on Gamma = H* + Gamma_22(hex), every sigma^k passes the momentum condition
    N p^2/2 in Z on I*, the even-order condition p.sigma^3 p even, and has an integer twisted
    degeneracy sqrt(det'(1 - theta)/|I*/I|) = 9, 9, 1, 9, 9."""
    rows = nsv_conditions()
    assert [r["degeneracy"] for r in rows] == [9, 9, 1, 9, 9]
    assert [r["disc_I"] for r in rows] == [144, 81, 256, 81, 144]
    assert all(r["momenta_ok"] and r["even_ok"] for r in rows)


def test_families_split_and_fibration():
    """R1243: h11 = 35, h21 = 11 by sectors; net 24 = 6 (bulk) + 3 x 6 (fixed points of E);
    every special fibre has chi = 24, so chi(Z) = chi(P^1) chi(K3) = 48 and families = chi(K3)."""
    tot = family_sectors()["totals"]
    assert tot == {"h11": 35, "h21": 11, "net": 24, "bulk": 6, "localized": 18, "per_point": 6}
    assert stringy_euler() == 48
    assert special_fibre_euler()["total"] == 24 and fibration_euler() == 48


def test_translation_character_is_3a():
    """R1244: the residual Z3 (translations of E by rho-fixed points) has trace 6 on the families,
    by the stringy fixed-point count and by the sector split; the families are 12 + 6w + 6wbar,
    the same Z3-module as H*(K3) under sigma^2 (6A^2 = 3A = 1^6 3^6)."""
    assert translation_trace() == 6 == family_sectors()["totals"]["bulk"]
    assert z3_multiplicities(24, 6) == {"1": 12, "w": 6, "wbar": 6}
    gram, sig = mukai_and_narain()["mukai"]
    assert invariant_lattice(gram, sig, 2)["rank"] == 12  # trivial part of sigma^2 on H*
    assert traces(sig)[2] == LEF[2] == 6


def test_three_times_eight_is_arithmetic_only():
    """R1244: 24 = 3 x 8 with 8 = cycles of 6A holds for (f1, f2) = (2, 6) only; the physical
    split is 6 + 3 x 6."""
    assert cycles_vs_families(2, 6) == (8, 8)
    assert cycles_vs_families(2, 4)[0] != cycles_vs_families(2, 4)[1]
