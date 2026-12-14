from fractions import Fraction
from itertools import product

from sympy import Matrix, Rational

from strings4d.mixed_six_e8_cartan import shifted_norm_ball, shifted_norm_shell


def test_shifted_ball_counts_boundary_and_interior_without_float_rounding():
    gram = Matrix([[2, -1], [-1, 2]])
    center = Matrix([[Rational(1, 3), Rational(-1, 3)]])
    bound = Rational(8, 3)
    expected = {}
    for a, b in product(range(-4, 5), repeat=2):
        p = Matrix([[a, b]]) + center
        cost = (p * gram * p.T)[0]
        if cost <= bound:
            expected[tuple(p)] = Fraction(cost)
    got = shifted_norm_ball(gram, center, bound)
    assert {tuple(p): d for p, d in got} == expected
    assert len(got) == len(expected)
    assert {tuple(p) for p in shifted_norm_shell(gram, center, bound)} == {
        p for p, d in expected.items() if d == bound
    }
