"""Exact visible necessary tests, with optional equal-height spectral flow."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isqrt, prod

import sympy as s


def reps(k):
    for p in range(k + 1):
        for q in range(p + 1):
            if p + q > k:
                continue
            for n in range(1, k + 2):
                for y in range(-isqrt(60 * k), isqrt(60 * k) + 1):
                    if p == q and y <= 0:
                        continue
                    if (y + 3 * (n - 1) + 2 * (p - q)) % 6:
                        continue
                    h = (
                        F(p * p + q * q + p * q + 3 * p + 3 * q, 3 * (k + 3))
                        + F(n * n - 1, 4 * (k + 2))
                        + F(y * y, 60 * k)
                    )
                    if h <= 1:
                        yield (p, q, n, y)


def weights(p, q):
    def sym(n):
        return [(i - j, j - (n - i - j)) for i in range(n + 1) for j in range(n + 1 - i)]

    def prod(p, q):
        return Counter((a - c, b - d) for a, b in sym(p) for c, d in sym(q))

    return list((prod(p, q) - prod(p - 1, q - 1)).elements())


def moment(vector, degree):
    out = Counter()
    for indices in product([i for i, t in enumerate(vector) if t], repeat=degree):
        out[tuple(sorted(indices))] += prod(vector[i] for i in indices)
    return out


def column(k, rep, dimension, spectral):
    p, q, n, y = rep
    eq = Counter()
    norm = {(0, 0): 2 * k, (0, 1): 2 * k, (1, 1): 2 * k, (2, 2): 2 * k, (3, 3): 30 * k}
    for w in range(1 - n, n, 2):
        z = y + 3 * w
        if p != q or z:
            eq["em", p, q, z if p != q else abs(z)] += 1 if p != q or z > 0 else -1
        for a, b in weights(p, q):
            v = (a + b, b, w, y)
            eq.update(moment(v, 1))
            if dimension == 4:
                eq.update(moment(v, 3))
            elif dimension == 8:
                for key, val in moment(v, 5).items():
                    eq[key] += 6 * val
                for key, val in moment(v, 3).items():
                    for pair, c in norm.items():
                        eq[tuple(sorted(key + pair))] -= 5 * c * val
            else:
                raise ValueError(dimension)
            if spectral:
                for sign in (-1, 1):
                    h = sign * (2 * (a + 2 * b) + 3 * w + y)
                    if abs(h) == 6 * k:
                        shift = k if h > 0 else 0
                        eq[
                            "flow",
                            sign * a,
                            sign * b - shift,
                            sign * w - shift,
                            sign * y - 5 * shift,
                        ] += sign if h < 0 else -sign
    return eq


def system(k, dimension=8, spectral=True):
    cols = [column(k, r, dimension, spectral) for r in reps(k)]
    keys = sorted(set().union(*cols), key=str)
    return s.Matrix([[col[key] for col in cols] for key in keys])


def observed(k, x):
    rr = list(reps(k))
    return tuple(
        sign * x[rr.index(r)]
        for sign, r in zip(
            (1, -1, -1, -1, 1),
            [(1, 0, 2, 1), (1, 0, 1, 4), (1, 0, 1, -2), (0, 0, 2, 3), (0, 0, 1, 6)],
            strict=True,
        )
    )


def costs(k):
    return [(p + 1) * (q + 1) * (p + q + 2) // 2 * n for p, q, n, y in reps(k)]


def bounded(limit):
    """Free integer entries of the level-two kernel after flow."""
    matrix = system(2)
    xs = s.symbols("x:17")
    basis = next(iter(s.linsolve((matrix, s.zeros(matrix.rows, 1)), xs)))
    free = sorted(set().union(*(t.free_symbols for t in basis)), key=xs.index)
    evaluate = s.lambdify(free, basis, "math")
    sizes = costs(2)
    bounds = [limit // sizes[xs.index(t)] for t in free]
    for args in product(*(range(-n, n + 1) for n in bounds)):
        x = evaluate(*args)
        size = sum(abs(t) * c for t, c in zip(x, sizes, strict=True))
        if size <= limit and min(observed(2, x)) >= 3:
            yield size, x
