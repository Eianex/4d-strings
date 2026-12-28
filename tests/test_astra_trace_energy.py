"""Directed controls for the D8 one-loop sign proof."""

from fractions import Fraction
from math import log, pi

from agents.astra.scripts.trace_energy import bounds, coefficients, integral


def test_pointwise_bounds():
    terms = coefficients(96)
    assert all((left - r) % 3 == 0 for left, r in terms)
    assert terms[0, 0] == -1476
    assert [(k, v) for k, v in terms.items() if sum(k) < 0] == [((-3, 0), 6)]
    assert terms[2, -1] == 26244
    diag, off, tail = bounds(96)
    assert tail < Fraction(2, 10**19)
    assert diag + tail < 287 < 1476
    assert off + tail < 3801 < 6 * 216 + 26244 // 9


def test_quadrature():
    low = integral(72, 24)
    high = integral(96, 48)
    assert max(abs(low[k] - v) for k, v in high.items()) < 1e-9
    assert abs(high["massless"] + 1476 * (1 / 6 + log(3) / 8)) < 1e-10
    assert abs(high["polar"] + high["other_off"] + 165.6297289125) < 1e-9
    assert abs(-sum(high.values()) / (2 * (2 * pi) ** 8) - 0.0001240748657822) < 1e-15
