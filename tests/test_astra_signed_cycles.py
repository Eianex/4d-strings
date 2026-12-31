"""Finite representation only. No claim about a string scattering amplitude."""

import sympy as sp


def actions(lengths, signed):
    turns, mirrors = [], []
    for d in lengths:
        eye = sp.eye(d)
        turns.append(eye[:, [(i + 1) % d for i in range(d)]])
        sign = -1 if signed and d > 1 else 1
        mirrors.append(sign * eye[:, [-i % d for i in range(d)]])
    return sp.diag(*turns), sp.diag(*mirrors)


def test_translation_candidates():
    for signed, count in [(False, 8), (True, 2)]:
        g, r = actions([1, 2, 3, 6] * 2, signed)
        identity = sp.eye(24)
        assert r * r == g**6 == identity
        assert r * g * r == g.T
        assert 24 - (g - identity).rank() == 8
        joint = (g - identity).col_join(r - identity).nullspace()
        assert len(joint) == count
        if signed:
            assert joint == [identity[:, 0], identity[:, 12]]


def test_sixth_to_third():
    g, r = actions([6], True)
    x = sp.Matrix(sp.symbols("x:6"))

    def cubic(v):
        return sum(v[i] ** 2 * (v[(i + 1) % 6] - v[i - 1]) for i in range(6))

    assert sp.expand(cubic(g * x) - cubic(x)) == 0
    assert sp.expand(cubic(r * x) - cubic(x)) == 0
    assert sp.expand(cubic(-r * x) + cubic(x)) == 0
    a, b = sp.symbols("a b")
    # Real sine waves with phases 1/6 and 2/6, divided by sin(pi/3).
    u = sp.Matrix([0, 1, 1, 0, -1, -1])
    v = sp.Matrix([0, 1, -1, 0, 1, -1])
    assert r * u == u and r * v == v
    assert (g + g.T) * u == u and (g + g.T) * v == -v
    assert sp.expand(cubic(a * u + b * v)) == 4 * a**2 * b - 4 * b**3
