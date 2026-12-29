"""4D inverse target. Integer X, physical hypercharge in sixths. No fitted string."""

from fractions import Fraction as F
from itertools import combinations_with_replacement, product

import numpy as np
from scipy.optimize import brentq

# Q,u,d,L,e,N. Each entry is (ordinary representation, conjugate).
X = (1, -1, -1, -9, 9, 9)
Y = (1, -4, 2, -3, 6, 0)
DIM = (6, 3, 3, 2, 1, 1)
PAIRS = (
    ((37, -19), (-35, 17)),
    (),
    ((-19, 37), (35, -17), (-1, -17), (35, -53)),
    ((-27, 45),),
    ((27, -45),),
    ((-27, 9),),
)
B = np.array([[1 / 3, 3, 2], [8 / 3, 0, 1], [2 / 3, 0, 1], [1, 1, 0], [2, 0, 0], [0, 0, 0]])
A = np.array([98.4, 29.58, 8.47])
K = np.array([5 / 3, 1, 1])
SM = np.array([41 / 6, -19 / 6, -7])
SUSY = np.array([11, 1, -3])
MZ = 91.19


def fields(pairs=PAIRS):
    for i, group in enumerate(pairs):
        yield from [(i, X[i], Y[i])] * 3
        for a, b in group:
            yield (i, a, Y[i])
            yield (i, b, -Y[i])
    yield (5, 18, 0)
    yield (5, -18, 0)


def anomalies(pairs=PAIRS):
    out = [0] * 6
    for i, x, y in fields(pairs):
        n = DIM[i]
        for j, v in enumerate(
            (
                (2, 1, 1, 0, 0, 0)[i] * x,
                (3, 0, 0, 1, 0, 0)[i] * x,
                n * y * y * x,
                n * y * x * x,
                n * x,
                n * x**3,
            )
        ):
            out[j] += v
    return tuple(out)


def candidates(i, positive, negative):
    for plus, minus in product(
        *(combinations_with_replacement(range(-2, 3), n) for n in (positive, negative))
    ):
        pairs = tuple(
            (X[i] + 18 * t, 18 * (sign - t) - X[i])
            for sign, ts in ((1, plus), (-1, minus))
            for t in ts
        )
        if any(max(abs(a), abs(b)) > 60 or -b in {X[i], *(u for u, _ in pairs)} for a, b in pairs):
            continue
        yield pairs


def search():
    # Signed multiplicities from the mixed anomalies. N conjugation is immaterial.
    for p in product(
        *(candidates(i, *n) for i, n in enumerate(((1, 1), (0, 0), (2, 2), (1, 0), (0, 1), (0, 1))))
    ):
        if not any(anomalies(p)):
            yield p


def levels():
    # Orthogonal hypercharge and X, nonabelian levels one.
    cost = (F(1, 3) + F(1, 4), F(1, 3), F(1, 3), F(1, 4), 0, 0)
    return [(F(x * x) / (1 - cost[i] - F(y * y, 60)), i, x) for i, x, y in fields()]


def running(counts=None, ratios=None, ky=5 / 3):
    if counts is None:
        counts = tuple(map(len, PAIRS))
    # Common scale v times a specified ratio per extra type.
    delta = np.asarray(counts) @ B
    shift = (
        np.zeros(3) if ratios is None else (np.asarray(counts) * np.log(ratios)) @ B / (2 * np.pi)
    )
    matrix = np.array([[ky, 1, 1], SM - SUSY, delta]).T

    def point(x):
        m = 5.27e17 * np.sqrt(4 * np.pi / x)
        inv, s, t = np.linalg.solve(matrix, A + shift - SUSY * np.log(m / MZ) / (2 * np.pi))
        return inv - x, m, MZ * np.exp(s * 2 * np.pi), m * np.exp(-t * 2 * np.pi)

    x = brentq(lambda z: point(z)[0], 3, 60)
    return (x, *point(x)[1:])


if __name__ == "__main__":
    print(anomalies(), max(levels()), running())
    print(
        "beta XX, YX",
        sum(DIM[i] * x * x for i, x, y in fields()),
        sum(DIM[i] * x * y for i, x, y in fields()) / 6,
    )
    for i in range(5):
        for z in (0.5, 2):
            r = np.ones(6)
            r[i] = z
            print(i, z, running(ratios=r))
    print(list(search()))


def contents(limit=9):
    """Signed pair counts. Omit cancelling N pairs, invisible to visible running."""
    for q in range(-limit, limit + 1):
        for u in range(-limit, limit + 1):
            ell = 1 - 3 * q
            d = -2 * q - u
            e = -1 + 2 * q - u
            signed = (q, u, d, ell, e, -2 * ell - e)
            room = (limit - sum(map(abs, signed))) // 2
            for j in range(room + 1):
                for add in combinations_with_replacement(range(5), j):
                    yield signed, tuple(abs(x) + 2 * add.count(i) for i, x in enumerate(signed))


def intersections(counts, ky=5 / 3):
    """Project away both unknown logarithms; split at the only possible turning point."""
    target = np.array([ky, 1, 1])
    delta = np.array(counts) @ B
    mat = np.array([SM - SUSY, delta]).T
    normal = np.cross(*mat.T)
    assert np.linalg.norm(normal) > 1e-8

    def rhs(x):
        return A - target * x - SUSY * np.log(5.27e17 * np.sqrt(4 * np.pi / x) / MZ) / (2 * np.pi)

    def f(x):
        return normal @ rhs(x)

    cuts = [3.0, 60.0]
    if abs(normal @ target) > 1e-9:
        turn = (normal @ SUSY) / (4 * np.pi * (normal @ target))
        if 3 < turn < 60:
            cuts.insert(1, turn)
    assert all(abs(f(x)) > 1.0e-7 for x in cuts)
    for a, b in zip(cuts, cuts[1:], strict=False):
        if f(a) * f(b) > 0:
            continue
        x = brentq(f, a, b)
        s, t = np.linalg.lstsq(mat, rhs(x), rcond=None)[0]
        lm = np.log(5.27e17 * np.sqrt(4 * np.pi / x))
        ls = np.log(MZ) + 2 * np.pi * s
        lv = lm - 2 * np.pi * t
        if np.log(1e3) < ls < lv < lm and np.log(1e10) < lv < np.log(1e16):
            yield x, np.exp(ls), np.exp(lv)
