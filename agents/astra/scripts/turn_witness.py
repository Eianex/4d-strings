"""Exact NS witnesses in the shift conventions of core-three, without spectrum scans."""

from fractions import Fraction as F
from itertools import product


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def witness(case, sign):
    y = tuple(F(n, 6) for n in (-2, -2, -2, 3, 3, 0, 0, 0))
    if case == "D4":
        order, a = 6, 1
        x = tuple(F(n, 6) for n in (3, 2, 1, 0))
        s = (sign, 0, F(1, 2), F(1, 6))
        p = y
        k = x
        r = (0, 0, F(2 * sign - 1, 2), F(1, 6))
        root = (0, 0, 0, 0)
    elif case == "A2+2A1":
        order, a = 12, 4
        # A2 highest root and the two A1 roots are orthogonal with squared length two.
        x = (F(1, 3), F(1, 4), F(1, 4))
        s = (sign, 0, F(1, 2), F(1, 3))
        p = tuple(F(n, 3) for n in (-1, -1, 2, 0, 0, 0, 0, 0))
        k = (F(1, 3), 0, 0)
        r = (0, 0, 0, F(1, 3))
        root = (-1, -1, -1)
    else:
        raise ValueError(case)
    scale = 1 if case == "D4" else 2
    assert tuple(u - a * v for u, v in zip(k, x, strict=True)) == root
    left = [u - a * v for u, v in zip(p, y, strict=True)]
    ns = [u - a * v for u, v in zip(r, s, strict=True)]
    assert all(v == int(v) for v in left + ns)
    assert sum(left) % 2 == 0 and sum(ns) % 2 == 1
    delta = 2 * dot(y, y) - scale * dot(x, x) - dot(s, s)
    assert order * delta % 2 == 0
    el = dot(p, p) - 1
    er = (scale * dot(k, k) + dot(r, r) - 1) / 2
    phase = 2 * dot(p, y) - scale * dot(k, x) - dot(r, s) - a * delta / 2
    return el, er, phase


def binary(det):
    # Reduced Gram matrix [[2a,b],[b,2c]], 0 <= b <= a <= c.
    return {
        (2 * a, b, 2 * c)
        for a, b, c in product(range(1, det + 1), range(det + 1), range(1, det + 1))
        if b <= a <= c and 4 * a * c - b * b == det
    }
