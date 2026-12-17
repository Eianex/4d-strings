"""Fast tests for notes/front-b-4.md (R1230-R1236). Runtime well under 1 s."""

from fractions import Fraction as F

from strings4d.front_b4 import (
    artebani_sarti,
    borcea_voisin_z3,
    frame_shape_multiplicities,
    generic_family_traces,
    orbit_identities,
    orbit_types,
    rational_multiplicities,
    scan_torus_actions,
    sigma,
    squarefree,
    supercharges,
    trace_of,
    twin_fixed_point_types,
    twin_level_matching,
    twin_on_heterotic,
    weierstrass_lefschetz,
)

SIX_A = {1: 2, 2: 2, 3: 2, 6: 2}


def test_orbit_types_uniform_for_squarefree():
    """R1230: square-free n with F(d) = 24/psi(d): every orbit type occurs 24/sigma(n) times."""
    for n in (2, 3, 6):
        assert squarefree(n)
        assert set(orbit_types(n).values()) == {F(24, sigma(n))}
    assert len(set(orbit_types(4).values())) > 1  # not square-free: not uniform


def test_half_third_sixth_is_orbifold_euler_balance():
    """R1230: K3/Z6 = 2 orbits of each type; chi = 2 sigma(6), chi(X/G) = 2 tau(6), chi^orb = 4,
    and the singular strata carry chi^orb 2(1/2 + 1/3 + 1/6) = 2 = the free stratum's 2."""
    ids = orbit_identities(6)
    assert ids == {
        "chi_X": 24, "chi_quotient": 8, "chi_orb": 4, "curves": 16,
        "singular_orb": 2, "free_orb": 2,
    }
    assert F(1, 2) + F(1, 3) + F(1, 6) == 1
    for n in (2, 3):
        assert orbit_identities(n)["singular_orb"] != orbit_identities(n)["free_orb"]


def test_twin_atiyah_bott():
    """R1232: an order-6 sigma with sigma* Omega = w Omega and Lefschetz number 2 has exactly two
    fixed points, both of weight (z^3, z^5), and no fixed curve."""
    assert twin_fixed_point_types() == [(0, 2)]


def test_twin_is_rationally_6a():
    """R1232: y^2 = x^3 + p(t), p even with four double roots, sigma = (w x, -y, -t)."""
    tr = weierstrass_lefschetz(4, 4)
    assert tr == {0: 24, 1: 2, 2: 6, 3: 8}
    assert rational_multiplicities(tr) == frame_shape_multiplicities(SIX_A)
    assert [weierstrass_lefschetz(d, 12 - 2 * d)[2] for d in (0, 2, 4, 6)] == [-6, 0, 6, 12]
    # sigma^2 is Artebani-Sarti type (n, k) = (4, 2): m = 6, g = 1, chi(Fix) = 6 = L(sigma^2)
    assert artebani_sarti(4, 2) == {"m": 6, "g": 1, "a": 4, "rank": 10, "chi_fix": 6}


def test_generic_family_has_symplectic_6a_but_no_twin():
    fam = generic_family_traces()
    assert fam[(1, 1, 1)] == (0, [24, 2, 6, 8, 6, 2])
    twins = [v for v in fam.values() if v[0] in (2, 4) and v[1][1:4] == [2, 6, 8]]
    assert twins == []


def test_twin_reproduces_6a_and_1_2_3_2():
    """R1233: left internal = 2^2 3^2 6^2, right internal = 3^2 (two 3-cycles), both traceless."""
    for rot in (F(1, 3), F(-1, 3)):
        d = twin_on_heterotic(rot)
        assert d["left_internal"] == frame_shape_multiplicities({2: 2, 3: 2, 6: 2})
        assert d["right_internal"] == frame_shape_multiplicities({3: 2})
        assert trace_of(d["left_internal"]) == 0 == trace_of(d["right_internal"])


def test_level_matching_forces_one_order_three_torus_plane():
    """R1234: level matching for sigma, sigma^2, sigma^3 holds iff exactly one torus plane turns
    by 1/3; then N = 2 comes out (4 of 8 spinor weights), and with no torus plane N = 0."""
    good = [t for t, ok in scan_torus_actions() if ok]
    assert all(sorted(abs(v) for v in t if v) == [F(1, 3)] for t in good)
    assert len(good) == 4
    assert [d for _, d, _ in twin_level_matching([F(-1, 3)])] == [F(-1, 6), F(-1, 3), F(-1, 2)]
    assert not all(ok for _, _, ok in twin_level_matching([]))
    assert supercharges([F(1, 3), F(-1, 3)]) == 4 and supercharges([F(1, 3)]) == 0


def test_borcea_voisin_cy3():
    """R1236: (X x E)/Z6 = (Y x E)/Z3: h11 = 35, h21 = 11, chi = 48 by two counts."""
    bv = borcea_voisin_z3(10, [0, 1], 4)
    assert bv == {"h11": 35, "h21": 11, "chi": 48, "chi_orbifold_formula": 48}
