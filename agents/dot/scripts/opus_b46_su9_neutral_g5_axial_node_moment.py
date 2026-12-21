"""Absolute Gram reduction of the tangential crossed-jet axial node pole."""

from fractions import Fraction as F
from functools import cache
from itertools import product

import numpy as np
import sympy as sp
from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_cubic_gram import rat
from opus_b46_su9_neutral_g5_outer_cauchy import reference_grams

NODES = (0, 3, 7, 11, 19, 29, 37, 43, 47, 53)
ALPHA = (F(1, 2),) + (F(5, 6),) * 9


@cache
def period(i, degree, digits=36):
    n = len(NODES)
    branch = tuple(map(rat, NODES))
    if i in (0, n):
        near = n - 1 if i == n else 0
        sign = 1 if i == n else -1
        left, right = -ALPHA[near], sum(ALPHA) - degree - 2

        def smooth(u, analytic):
            k = 1 - u
            x = branch[near] * k + sign * u
            units = (
                ((sign * (branch[near] - b)) * k + u, al)
                for j, (b, al) in enumerate(zip(branch, ALPHA, strict=True))
                if j != near
            )
            return x**degree * (-sum(rat(al) * q.log(analytic=analytic) for q, al in units)).exp()
    else:
        lo, hi = i - 1, i
        left, right = -ALPHA[lo], -ALPHA[hi]
        width = branch[hi] - branch[lo]

        def smooth(u, analytic):
            x = branch[lo] + width * u
            units = (
                ((x - b) if j < lo else (b - x), al)
                for j, (b, al) in enumerate(zip(branch, ALPHA, strict=True))
                if j not in (lo, hi)
            )
            return (
                x**degree
                * width ** rat(1 + left + right)
                * (-sum(rat(al) * q.log(analytic=analytic) for q, al in units)).exp()
            )

    assert left > -1 and right > -1

    def half(j):
        a, b = (left, right) if j == 0 else (right, left)

        def f(t, analytic):
            h = t**6 / 2
            u = h if j == 0 else 1 - h
            return (
                3
                * arb(2) ** (-rat(a))
                * t ** int(6 * a + 5)
                * (rat(b) * (1 - h).log(analytic=analytic)).exp()
                * smooth(u, analytic)
            )

        tol = arb(10) ** (-digits)
        return acb.integral(f, 0, 1, abs_tol=tol, rel_tol=tol)

    z = half(0) + half(1)
    assert z.is_finite() and z.imag.contains(0)
    return z.real


def primitive_at_node(degree, digits=36):
    """The two seams incident to zero have no imaginary primitive contribution."""
    n = len(NODES)
    phase = [sum(ALPHA[i:]) for i in range(n + 1)]
    tail = [period(i, -1, digits) for i in range(2, n + 1)]
    vals = []
    for m in range(degree + 1):
        intervals = {j: period(j, m, digits) for j in range(1, n)}
        vals.append(
            sum(
                w
                * sum(
                    (arb.pi() * rat(phase[j] - phase[i])).sin() * intervals[j] for j in range(1, i)
                )
                for i, w in enumerate(tail, 2)
            )
        )
    return vals


def moments(*, verbose=True):
    z = sp.Symbol("z")
    Q = sp.prod(z - b for b in NODES[1:])
    g = Q / Q.subs(z, 0)
    reducer = sp.Poly(sp.cancel((1 - g) / z) + sp.diff(g, z) / 3, z)
    assert reducer.degree() == 8 and reducer.nth(8) == 2 / Q.subs(z, 0)
    ctx.dps = 72
    n = len(NODES)
    phases = [sum(ALPHA[i:]) for i in range(n + 1)]
    parts = [[period(i, k) for i in range(1, n)] for k in range(9)]
    gram = [[arb(0) for _ in range(7)] for _ in range(9)]
    for k in range(7):
        pn = [period(i, k) for i in range(n + 1)]
        check = sum(acb(0, -arb.pi() * rat(a)).exp() * v for a, v in zip(phases, pn, strict=True))
        assert check.contains(0)
        coeff = [
            sum((arb.pi() * rat(phases[i] - phases[j])).sin() * pn[j] for j in range(i + 1, n + 1))
            for i in range(1, n)
        ]
        for m in range(9):
            gram[m][k] = sum(a * b for a, b in zip(parts[m], coeff, strict=True))
    row = [sum(rat(F(reducer.nth(m))) * gram[m][k] for m in range(9)) for k in range(7)]
    direct = primitive_at_node(6)
    assert all(a.overlaps(b) for a, b in zip(row, direct, strict=True))
    checkA, checkC = reference_grams(np.array(NODES, float))
    assert all(gram[m][k].overlaps(checkC[m][k]) for m in range(7) for k in range(7))
    if verbose:
        print("G00", gram[0][0])
    for k, v in enumerate(row):
        if verbose:
            print("axial node", k, v, "/G00", v / gram[0][0], flush=True)
        assert not v.contains(0)
    return checkA[0][0], row


def both_rows(*, verbose=True):
    global ALPHA
    ga00, crow = moments(verbose=verbose)
    saved = ALPHA
    try:
        ALPHA = (F(1, 2),) * len(NODES)
        period.cache_clear()
        ctx.dps = 60
        arow = primitive_at_node(3)
    finally:
        ALPHA = saved
        period.cache_clear()
    for k, v in enumerate(arow):
        if verbose:
            print("A node", k, v, "/G00", v / ga00, flush=True)
        assert not v.contains(0)
    return arow, crow


def precise_c_gram(digits=84):
    ctx.dps = digits + 30
    phases = [sum(ALPHA[i:]) for i in range(len(NODES) + 1)]
    n = len(NODES)
    vals = {}
    for m in range(7):
        row = [period(i, m, digits) for i in range(n + 1)]
        check = sum(acb(0, -arb.pi() * rat(a)).exp() * v for a, v in zip(phases, row, strict=True))
        assert check.contains(0)
        vals[m] = row
    coeff = {
        (p, i): sum(
            (arb.pi() * rat(phases[i] - phases[j])).sin() * vals[p][j] for j in range(i + 1, n + 1)
        )
        for p in range(7)
        for i in range(1, n)
    }
    out = {
        (m, p): sum(vals[m][i] * coeff[p, i] for i in range(1, n))
        for m, p in product(range(7), repeat=2)
    }
    assert all(v.overlaps(out[p, m]) for (m, p), v in out.items())
    out.update({(-1, i): v for i, v in enumerate(primitive_at_node(6, digits))})
    return out


if __name__ == "__main__":
    both_rows()
