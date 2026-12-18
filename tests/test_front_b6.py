"""Fast tests for notes/front-b-6.md (R1250-R1256). Runtime a few seconds."""

import itertools
from fractions import Fraction as F

import sympy as sp

from strings4d.front_b6 import (
    curve_flux_term,
    eigen_euler,
    fixed_rank_mod3,
    flat_shift_obstruction,
    lefschetz_p1,
    lefschetz_y,
    locally_consistent,
    point_families,
    su3_families,
    su3_local,
    three_v2,
    twisted_ground_group,
    twisted_tangent,
    untwisted_index,
)


def test_lefschetz_conventions():
    """R1251: the Atiyah-Bott convention on P^1 and the fixed locus of tau on Y (L(tau, O) = 1 +
    conj of the H^{2,0} eigenvalue, i.e. -omega)."""
    a = sp.Rational(5, 7)
    assert lefschetz_p1(a, 3) == sum(a ** (-j) for j in range(4))
    pts = [[0]] * 4
    cur = {0: [(0, 1, 0)], 1: [(0, 1, 0)]}
    w = sp.exp(2 * sp.pi * sp.I / 3)
    assert sp.simplify(sp.expand_complex(lefschetz_y(1, pts, cur) - (1 + w**2))) == 0


def test_bulk_index_of_the_twisted_standard_embeddings():
    """R1251/R1253: bulk singlets 6, -6, 0 for TY (x) z^c + O(z^(1-2c)); standard = 6."""
    assert [untwisted_index(*twisted_tangent(c)) for c in range(3)] == [6, -6, 0]
    # chi(Y, W) = 6 - 24 = -18 splits into integers over the three characters
    for c in range(3):
        parts = eigen_euler(*twisted_tangent(c), chi_total=-18)
        assert all(sp.sympify(x).is_integer for x in parts) and sum(parts) == -18


def test_local_modular_invariance_and_flat_obstruction():
    """R1252: points need 3v^2 = 0, curves 3v^2 = 2/3 (mod 2); flat bundles fail; SU(3) is forced
    to scalar characters at the points and the regular ones on the curves."""
    assert flat_shift_obstruction()
    assert three_v2((1, 1, 1)) == 0 and three_v2((0, 1, 2)) == F(2, 3)
    scalar = [(e, e, e) for e in range(3)]
    triples = [t for t in itertools.combinations_with_replacement(range(3), 3) if sum(t) % 3 == 0]
    ok = {(p, c) for p in triples for c in triples if locally_consistent(p, c)}
    assert ok == {(p, (0, 1, 2)) for p in map(tuple, map(sorted, scalar))}
    for c in range(3):
        pts, cur = twisted_tangent(c)
        assert locally_consistent(pts[0], [x[0] for x in cur[0]], hidden=False)


def test_twisted_counts_reproduce_24_minus_24_and_0():
    """R1253: one family per point for the standard shift, -1 for its conjugate, 0 trivial; the
    curve term is the degree of the invariant eigenline (C0 of the standard embedding gives 2)."""
    assert [point_families((e, e, e)) for e in range(3)] == [0, 1, -1]
    assert curve_flux_term((0, 1, 2), (1, -1, 0)) == {"A": -1, "B": 0, "C": 0}
    assert curve_flux_term((0, 1, 2), (0, 1, -1)) == {"A": 0, "B": 0, "C": 0}
    std = su3_families((1, 1, 1, 1), (2, 0, -2), (0, 0, 0))
    assert std == {"s": 6, "delta": 6, "families": 24}
    dual = su3_families((2, 2, 2, 2), (-2, 2, 0), (0, 0, 0))
    self_dual = su3_families((0, 0, 0, 0), (0, -2, 2), (0, 0, 0))
    assert dual["families"] == -24 and self_dual["families"] == 0


def test_bulk_equals_triplets_so_families_are_4_delta():
    """R1254: for every SU(3) local datum allowed by R1252, s = delta, so families = 4 delta: never
    3, and 'zero bulk + one triplet' is impossible."""
    for es in [(0, 0, 0, 0), (1, 0, 0, 0), (2, 0, 0, 0), (1, 2, 0, 0)]:
        for a, b in [((0, 0, 0), (0, 0, 0)), ((1, -1, 0), (0, 0, 0)), ((0, 0, 0), (1, 0, -1)),
                     ((2, -3, 1), (-1, 1, 0))]:
            r = su3_families(es, a, b)
            assert r["s"] == r["delta"] and r["families"] == 4 * r["delta"]
    pts, cur = su3_local((0, 0, 0, 0), (0, 1, -1), (0, 0, 0))
    assert untwisted_index(pts, cur) == 0


def test_su5_extension_with_three_bulk_families():
    """R1255: TY (x) z^2 + 3 O(z) is locally consistent (no hidden shift) with exactly 3 bulk
    families; its points add one family each (twisted part on C0 not settled)."""
    pts, cur = twisted_tangent(2, (1, 1, 1))
    assert locally_consistent(pts[0], [x[0] for x in cur[0]], hidden=False)
    assert untwisted_index(pts, cur) == 3
    assert point_families((0, 0, 1, 1, 1)) == 1


def test_twisted_ground_states_of_the_asymmetric_orbifold():
    """R1250: A_k = K/(1 - sigma^k)Gamma is (Z/3)^4, (Z/3)^4, 0 (orders D^2 = 81, 81, 1) and
    sigma fixes all of A_1 and A_2."""
    assert [fixed_rank_mod3(k, b) for k in (1, 2) for b in (1, 3)] == [(4, 4)] * 4
    kmat, rel, _ = twisted_ground_group(3)
    assert kmat.shape[1] == 8 and all(x.is_integer for x in rel)
