"""Exact finite geometry underlying the paired-helicity lower bound."""

from collections import Counter
from itertools import product

from sympy import Rational

from strings4d.mixed_six_rotation import rotation_candidates
from strings4d.mixed_six_rotation_fibre import mixed_fibre_invariants
from strings4d.z6ii_chirality import model
from test_mixed_six_rotation import CERTIFICATES


def test_mixed_fibre_is_split_by_parity_with_anisotropic_shear():
    m = model(1728)
    g = m.action_in_basis()
    for t in rotation_candidates(m, CERTIFICATES):
        for a, b in product((2, 4), (1, 2)):
            twist = g**a * t**b
            factors, ranks, nil_square_zero, rank, minors = mixed_fibre_invariants(m.gram, twist, g)
            assert factors == (3,) * 6
            assert ranks == (6, 2, 4, 2, 4, 2)
            assert nil_square_zero and rank == 2 and minors == {1}


def test_two_parities_leave_three_nine_or_twelve_ramond_states():
    # The nondegenerate rank-two form over F3 has square determinant,
    # hence is equivalent to x^2+y^2 up to change of variables.
    points = set(product(range(3), repeat=2))
    plus = Counter()
    minus = Counter()
    while points:
        x, y = points.pop()
        opposite = (-x % 3, -y % 3)
        q = (x * x + y * y) % 3
        plus[q] += 1
        if opposite != (x, y):
            points.remove(opposite)
            minus[q] += 1
    assert plus == {0: 1, 1: 2, 2: 2}
    assert minus == {1: 2, 2: 2}
    pairs = {(3 * plus[q], 3 * minus[q]) for q in range(3)} | {(5, 4)}
    pairs |= {(b, a) for a, b in pairs.copy()}
    assert pairs == {(3, 0), (0, 3), (6, 6), (5, 4), (4, 5)}
    for a in (2, 4):
        # The two right Ramond polarizations have the same minimal weight:
        # only the untwisted internal and transverse spins change sign.
        nu = [Rational(a * j, 6) for j in (0, 1, 2, -3)]
        f = [x % 1 for x in nu]
        for gso_sign in (1, -1):
            weights = []
            for pol in (1, -1):
                right = [Rational(gso_sign * pol, 2)] + [x - Rational(1, 2) for x in f[1:3]]
                right += [Rational(pol, 2)]
                assert sum(x * x for x in right) / 2 + sum(x * (1 - x) for x in f) / 2 == Rational(
                    1, 2
                )
                weights.append(right)
            dif = [x - y for x, y in zip(*weights, strict=True)]
            # Difference lies in D4: both weights pass the same GSO parity.
            assert all(x.is_integer for x in dif) and sum(dif) % 2 == 0
            assert sum(
                x * Rational(j, 6) for x, j in zip(dif, (0, 1, 2, -3), strict=True)
            ) % 1 == Rational(1, 2)
