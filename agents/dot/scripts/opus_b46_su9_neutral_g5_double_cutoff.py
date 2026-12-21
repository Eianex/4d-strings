"""Witness the AA/CC shape signs in the common rational cutoff."""

from fractions import Fraction as F
from itertools import permutations

import sympy as sp
from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_shape_periods import c_gram, legendre


def degree_checks():
    a, b, t = sp.symbols("a b t")
    left = (
        b * (t - a) * (a - a * t - b + t),
        b * (t - a) * (1 - b),
    )
    right = (
        a * b * (1 - t) ** 2,
        b * t * (1 - a) * (1 - t),
        a * t * (1 - b) * (1 - t),
        t**2 * (1 - a) * (1 - b),
    )
    for p in left:
        assert sp.Poly(p, a, b).total_degree() <= 3
        assert sp.degree(p, a) <= 2 and sp.degree(p, b) <= 2
        q = sp.cancel(p / (b * (t - a)))
        assert sp.denom(q) == 1
        assert sp.Poly(q, a, b).total_degree() <= 1
    for p in right:
        assert sp.degree(p, a) <= 1 and sp.degree(p, b) <= 1
        assert p.subs({b: 0, t: 0}) == 0
        assert p.subs({a: 0, t: 0}) == 0

    # S/m² descends through the six changes of anchor.
    z = ((F(0), F(0)), (F(1), F(0)), (F(13, 25), F(2, 7)))

    def d2(i, j):
        return sum((x - y) ** 2 for x, y in zip(z[i], z[j], strict=True))

    for i, j, k in permutations(range(3)):
        d = d2(i, j)
        sides = (F(1), d2(i, k) / d, d2(j, k) / d)
        assert sum(sides) / max(sides) == (1 + d2(0, 2) + d2(1, 2)) / max(1, d2(0, 2), d2(1, 2))


def signed_box():
    ctx.prec = 128
    t = acb(arb(arb(49) / 100, arb(1) / 1000), arb(arb(1) / 100, arb(1) / 1000))
    assert abs(t) < abs(1 - t) < 1 and t.imag > 0
    u, v, s = t.real, t.imag, abs(t) ** 2
    H = c_gram(t)
    g, k = H[0][0].real, H[1][1].real
    rho, nu = H[0][1].real, H[0][1].imag
    d = s * g + (s - u + 1) * k - (s + u) * rho + v * nu
    assert d > 0
    w = abs(t * (1 - t)) ** (-arb(5) / 3) / (1 + abs(t) ** 2 + abs(1 - t) ** 2).sqrt()
    area = (arb(2) / 1000) ** 2
    aa = 4 * abs(1 - t + t * t) ** 2 * legendre(t) ** 2 * w * area
    cc = arb(2) / 3 * d**2 * w * area
    assert aa > arb("0.05517") and cc > arb("0.02650")
    print("AA -(J0+J1) >", aa.lower().str(22))
    print("CC -I_K >", cc.lower().str(22))


if __name__ == "__main__":
    degree_checks()
    signed_box()
