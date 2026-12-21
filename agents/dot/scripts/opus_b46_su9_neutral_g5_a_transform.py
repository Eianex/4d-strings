"""Rigorous single A Cauchy transform at a real nonbranch C."""

from bisect import bisect_right
from fractions import Fraction as F
from math import prod

from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_cubic_gram import gram, piece, rat

SIN = (0, 1, 0, -1)
COS = (1, 0, -1, 0)


def integrate(f):
    tol = arb("1e-41")
    v = acb.integral(f, 0, 1, abs_tol=tol, rel_tol=tol)
    assert v.is_finite() and v.imag.contains(0)
    return v.real


def arc(lo, hi, f):
    """Integral f(x) dx/sqrt((x-lo)(hi-x)) with both endpoints smoothed."""

    def end(t, analytic, sign):
        y = t * t / 2
        x = lo + (hi - lo) * y if sign > 0 else hi - (hi - lo) * y
        return arb(2).sqrt() * f(x, analytic) / (1 - y).sqrt(analytic=analytic)

    return sum(integrate(lambda t, a, s=s: end(t, a, s)) for s in (1, -1))


def divdiff(others, x, c):
    """(prod(sign*(x-b))-prod(sign*(c-b)))/(x-c), no division by x-c."""
    total, previous = acb(0), acb(1)
    suffix = [acb(1)]
    for b, s in reversed(others):
        suffix.append(suffix[-1] * s * (c - b))
    for j, (b, s) in enumerate(others):
        total += previous * s * suffix[len(others) - j - 1]
        previous *= s * (x - b)
    return total


def table(nodes, c):
    N = len(nodes)
    assert N % 2 == 0 and list(nodes) == sorted(set(nodes)) and c not in nodes
    at = bisect_right(nodes, c)
    assert 0 < at < N
    b = tuple(map(rat, nodes))
    c = rat(c)
    periods = [[piece(b, i, F(1, 2), p) for i in range(N + 1)] for p in range(4)]
    K = []
    for i in range(1, N):
        lo, hi = b[i - 1 : i + 1]
        rest = [(x, 1) for x in b[: i - 1]] + [(x, -1) for x in b[i + 1 :]]

        def w(x, analytic, rest=rest):
            S = acb(1)
            for root, sign in rest:
                S *= acb(sign * (x - root)).sqrt(analytic=analytic)
            return S

        if at == i:
            w0 = w(c, False)

            def pv(x, analytic, rest=rest, w0=w0, w=w):
                r = w(x, analytic)
                return -divdiff(rest, x, c) / (r * w0 * (r + w0))
        else:

            def pv(x, analytic, w=w):
                if analytic and (x - c).contains(0):
                    return acb("nan")
                return 1 / (w(x, analytic) * (x - c))

        K.append(arc(lo, hi, pv))

    # From c to the next root: x=hi-(hi-c)t², keeping the other roots regular.
    hi = b[at]

    def tail(t, analytic, p):
        x = hi - (hi - c) * t * t
        U = acb(1)
        for j, r in enumerate(b):
            if j != at:
                U *= ((x - r) if j < at else (r - x)).sqrt(analytic=analytic)
        return 2 * (hi - c).sqrt() * x**p / U

    local = [integrate(lambda t, a, p=p: tail(t, a, p)) for p in range(4)]
    f0 = 1 / prod(abs(c - x).sqrt() for x in b)
    E = []
    for p in range(4):
        J = [
            sum(SIN[(j - i) % 4] * periods[p][j] for j in range(i + 1, N + 1)) for i in range(1, N)
        ]
        mean = -f0 * (
            local[p] + sum(COS[(j - at) % 4] * periods[p][j] for j in range(at + 1, N + 1))
        )
        E.append(sum(x * y for x, y in zip(J, K, strict=True)) - arb.pi() * mean)
    A = gram(nodes, F(1, 2), 3)
    result = [[E[p] for p in range(4)]]
    for m in range(4):
        result.append([A[m][p] + c * result[-1][p] for p in range(4)])
    return result


def numeric_check(nodes, c):
    """Independent floating-point replay using the Chebyshev edge projection."""
    import numpy as np
    from opus_b46_su9_neutral_g5_cauchy_boundary import (
        _cjump,
        _gauss_grid,
        _node_data,
        _parts,
        _ta,
    )
    from opus_b46_su9_neutral_g5_outer_cauchy import phase, samples, weighted

    # Scale the geometry before projection.
    scale = 64
    b = np.asarray(nodes, complex) / scale
    x = c / scale
    seg = bisect_right(nodes, c) - 1
    u = ((x - b[seg]) / (b[seg + 1] - b[seg])).real
    s0 = u ** (1 / 6) / (u ** (1 / 6) + (1 - u) ** (1 / 6))
    edges = [_parts(b, j) for j in range(len(b) - 1)]
    s, w, _ = _gauss_grid(28, 9)
    aa = np.repeat(0.5, len(b))
    U = np.zeros((2, 4), complex)
    bank = []
    cc = []
    for i in reversed(range(len(edges))):
        e = edges[i]
        n = _node_data(e, s)
        z = n[0]
        v = weighted(e, n, i, aa, np.zeros_like(aa))
        ix = ((z[None, :, :] ** np.arange(4)[:, None, None] * v) @ w).sum(axis=-1)
        P = phase(i, aa)
        left = U - P[:, None] * ix
        cc.append(
            np.array(
                [
                    [samples(e, i, m, _cjump(P[1] / P[0], *U[:, p]), 128, aa) for p in range(4)]
                    for m in range(5)
                ]
            )
        )
        if i == seg:
            bank = [
                (_node_data(e, np.array([[s0]])), P[0], P[1] / P[0], *U[:, p], *left[:, p])
                for p in range(4)
            ]
        U = left
    cc.reverse()
    err = []
    out = np.array(
        [
            [
                _ta(edges, [v[m, p] for v in cc], seg, (m, p), bank[p], err)[0, 0]
                * scale ** (m + p + 1 - len(b))
                for p in range(4)
            ]
            for m in range(5)
        ]
    )
    return out


if __name__ == "__main__":
    ctx.dps = 55
    nodes = (0, 3, 7, 11, 19, 29, 37, 43, 47, 53)
    bounds = table(nodes, 17)
    ref = numeric_check(nodes, 17)
    E = max(abs(ref[m, p] / float(bounds[m][p]) - 1) for m in range(5) for p in range(4))
    print("Cauchy anchors p=0..3", bounds[0], flush=True)
    print("maximum relative difference from Chebyshev replay", E, flush=True)
    assert E < 1e-8
