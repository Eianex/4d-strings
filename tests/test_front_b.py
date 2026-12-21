"""Front B-1 (notes/front-b-1.md, R1200-R1206). Fast: about 15 s, most of it the deep-hole build."""

from fractions import Fraction

from strings4d.frame_shapes import fixed_points, order
from strings4d.front_b import (
    M24_SHAPES,
    SM_FIELDS,
    a5_fixed_blocks,
    all_powers_massless,
    cusp_orders,
    dedekind_psi,
    divisors,
    eta_character_discriminant,
    eta_product_coeffs,
    eta_weight,
    forced_fixed,
    forced_shape,
    genus_x0,
    is_hecke_eigenform,
    principle_solutions,
    sigma,
    z6_phase,
)


def test_forced_fixed_is_24_over_psi():
    """R1200: F(d) = 24 phi(d) / J_2(d) = 24 / psi(d)."""
    for d in range(1, 30):
        assert forced_fixed(d) == Fraction(24, dedekind_psi(d))
    assert [dedekind_psi(n) for n in (2, 3, 4, 6, 8)] == [3, 4, 6, 12, 12]


def test_principle_solutions_are_the_m24_shapes_with_a_fixed_point():
    """R1200: the forced shapes are exactly the M24 cycle shapes with a fixed point, and for
    each of them D - 2 = fixed strands = 24 / psi(N)."""
    sols = principle_solutions(40)
    with_fixed = {order(s): dict(s) for s in M24_SHAPES.values() if fixed_points(s)}
    assert sols == with_fixed
    for n, s in sols.items():
        assert fixed_points(s) * dedekind_psi(n) == 24
        assert all_powers_massless(s)
    for s in M24_SHAPES.values():  # in M24, all powers massless <=> a fixed point
        assert all_powers_massless(s) == (fixed_points(s) > 0)
    assert forced_shape(6) == M24_SHAPES["6A"]


def test_six_is_the_only_perfect_order():
    """R1201: the twisted vacua -1/d (d | N, d > 1) add up to the untwisted -1 only for N = 6."""
    sols = principle_solutions(40)
    assert [n for n in sols if sigma(n) == 2 * n] == [6]
    smooth = [n for n in sols if all(p in (2, 3) for p in range(2, n + 1) if n % p == 0
                                     and all(p % q for q in range(2, p)))]
    assert smooth == [1, 2, 3, 4, 6, 8]
    assert [n for n in smooth if dedekind_psi(n) == 12] == [6, 8]
    assert sum(Fraction(1, d) for d in divisors(6) if d > 1) == 1
    assert sum(Fraction(1, d) for d in divisors(8) if d > 1) == Fraction(7, 8)


def test_eta_products_6a_versus_8a():
    """R1202: eta_6A is the weight-4 newform of level 6 with trivial character and a simple zero
    at each of the 4 cusps of X_0(6); eta_8A has weight 3, character of discriminant -8 (core -2)
    and zeros of order 1/2 at two cusps. Both levels have genus 0; both are Hecke eigenforms."""
    s6, s8 = M24_SHAPES["6A"], M24_SHAPES["8A"]
    assert eta_product_coeffs(s6, 9)[1:] == [1, -2, -3, 4, 6, 6, -16, -8, 9]
    assert eta_weight(s6) == 4 and eta_character_discriminant(s6) == 1
    assert set(cusp_orders(s6).values()) == {1} and len(cusp_orders(s6)) == 4
    assert eta_weight(s8) == 3 and eta_character_discriminant(s8) == -2
    assert sorted(cusp_orders(s8).values()) == [Fraction(1, 2), Fraction(1, 2), 1, 1]
    assert genus_x0(6) == 0 and genus_x0(8) == 0
    assert is_hecke_eigenform(s6, 60) and is_hecke_eigenform(s8, 60)


def test_standard_model_z6_condition():
    """R1204 (literature check): t/3 + d/2 + Y = 0 mod 1 for every SM field; for Q it reads
    1/3 + 1/2 + 1/6 = 1."""
    assert all(z6_phase(t, d, y) == 0 for _, t, d, y in SM_FIELDS)
    _, t, d, y = SM_FIELDS[0]
    assert (Fraction(t, 3), Fraction(d, 2), y) == (Fraction(1, 3), Fraction(1, 2), Fraction(1, 6))


def test_a5_grading_blocks():
    assert a5_fixed_blocks(2) == [[0, 2, 4], [1, 3, 5]]  # su(3) + su(3) + u(1)
    assert a5_fixed_blocks(3) == [[0, 3], [1, 4], [2, 5]]  # su(2)^3 + u(1)^2


def test_deep_hole_roots_by_twist():
    """R1205: in the deep-hole orbifold A5,6 + C2,3 + A1,2 the roots of the 1/3-twisted sectors
    (g^2, g^4) form A2 + A2 (inside A5) + A1 + A1 (long roots of C2); those of the 1/2-twisted
    sector (g^3) form A1^3 (inside A5) + A1 (short roots of C2) + A1 (the A1,2)."""
    from strings4d.front_b import root_subsystem
    from strings4d.leech_orbifold import SixAOrbifold, weight_one_summary

    orb = SixAOrbifold.build(h_lambda=[5, 1, 3, 4, 2, 5, 4, 0])
    s = weight_one_summary(orb)
    third = sorted((k, n, r) for k, n, r in root_subsystem(orb, s, {2, 4}))
    half = sorted((k, n, r) for k, n, r in root_subsystem(orb, s, {3}))
    assert third == [(0, 6, 2), (0, 6, 2), (1, 2, 1), (1, 2, 1)]
    assert half == [(0, 2, 1), (0, 2, 1), (0, 2, 1), (1, 2, 1), (2, 2, 1)]
