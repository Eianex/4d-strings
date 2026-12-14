from fractions import Fraction

import pytest

from strings4d.frame_shapes import (
    M6A,
    fixed_points,
    is_balanced,
    level_matching_ok,
    order,
    rule_shape,
    strands,
    twisted_degeneracies,
    twisted_vacuum,
)

RULE = [(1, 24), (2, 8), (3, 6), (5, 4), (6, 2), (7, 3), (11, 2), (14, 1), (15, 1), (23, 1)]


@pytest.mark.parametrize(("n", "m"), RULE)
def test_rule_shapes_massless_and_consistent(n, m):
    s = rule_shape(n, m)
    assert strands(s) == 24
    assert order(s) == n
    assert twisted_vacuum(s) == Fraction(-1, n)  # first level 1/N is massless
    assert fixed_points(s) == m  # D - 2
    assert is_balanced(s)
    assert level_matching_ok(s)


def test_6a_twisted_spectrum_first_levels():
    spec = twisted_degeneracies(M6A, 6)
    # tachyonic twisted vacuum, then the D - 2 = 2 massless states alpha_{-1/6} on the 6-cycles
    assert spec[0] == (Fraction(-1, 6), 1)
    assert spec[1] == (Fraction(0), 2)
    # level 1/6: alpha_{-1/6}^2 (3 states) + alpha_{-1/3} on the two 6-cycles and two 3-cycles
    assert spec[2] == (Fraction(1, 6), 3 + 2 + 2)


def test_untwisted_bosonic_string_recovered():
    spec = twisted_degeneracies({1: 24}, 2)
    assert spec[0] == (Fraction(-1), 1)  # tachyon
    assert spec[1] == (Fraction(0), 24)  # massless level of the bosonic string
    assert spec[2] == (Fraction(1), 324)
