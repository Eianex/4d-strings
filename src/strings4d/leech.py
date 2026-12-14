"""Golay code, Mathieu group M24, Leech lattice and fixed sublattices (exact integer arithmetic).

Conventions: the Leech lattice is realised in Z^24 with inner product x.y/8 (Conway-Sloane
construction from the extended binary Golay code); every vector below is an integer 24-vector in
these "scaled" coordinates. Coordinates 0..22 are F_23, coordinate 23 is infinity.

Used by ``strings4d.leech_orbifold`` and ``notes/leech-6a-orbifold.md``.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import isqrt

import numpy as np

P = 23
INF = 23

# An element of M24 with cycle shape 1^2 2^2 3^2 6^2 (class 6A): i -> ELEMENT_6A[i].
# Found by a random walk in <s, t, u, delta>; membership is re-checked in the tests and in Lean
# (lean/FourDStrings/LeechSixA.lean).
ELEMENT_6A: tuple[int, ...] = (4, 0, 2, 10, 1, 6, 19, 7, 18, 20, 12, 16, 3, 17, 5, 13, 15, 23,
                               14, 8, 9, 22, 21, 11)

Perm = tuple[int, ...]


# ---------------------------------------------------------------------------------------------
# Golay code and M24


def _rref2(m: np.ndarray) -> tuple[np.ndarray, list[int]]:
    m = m.copy() % 2
    r = 0
    piv = []
    for c in range(m.shape[1]):
        p = next((i for i in range(r, m.shape[0]) if m[i, c]), None)
        if p is None:
            continue
        m[[r, p]] = m[[p, r]]
        for i in range(m.shape[0]):
            if i != r and m[i, c]:
                m[i] ^= m[r]
        piv.append(c)
        r += 1
    return m[:r], piv


def golay_basis() -> np.ndarray:
    """12 x 24 row-reduced generator matrix of the extended quadratic-residue code (Golay)."""
    squares = {(x * x) % P for x in range(1, P)}
    rows = []
    for i in range(P):
        v = np.zeros(24, dtype=np.int64)
        for q in squares | {0}:
            v[(q + i) % P] = 1
        rows.append(v)
    rows.append(np.ones(24, dtype=np.int64))
    basis, _ = _rref2(np.array(rows))
    return basis


def weight_enumerator(basis: np.ndarray) -> dict[int, int]:
    counts: dict[int, int] = {}
    for coeffs in product([0, 1], repeat=basis.shape[0]):
        w = int((np.array(coeffs) @ basis % 2).sum())
        counts[w] = counts.get(w, 0) + 1
    return dict(sorted(counts.items()))


def preserves_code(perm: Perm, basis: np.ndarray) -> bool:
    images = np.zeros_like(basis)
    for k, row in enumerate(basis):
        for i in range(24):
            if row[i]:
                images[k, perm[i]] = 1
    m, _ = _rref2(np.vstack([basis, images]))
    return m.shape[0] == basis.shape[0]


def _inv(x: int) -> int:
    return pow(x, P - 2, P)


def mobius(a: int, b: int, c: int, d: int) -> Perm:
    def f(i: int) -> int:
        if i == INF:
            return INF if c % P == 0 else (a * _inv(c)) % P
        den = (c * i + d) % P
        return INF if den == 0 else ((a * i + b) * _inv(den)) % P
    return tuple(f(i) for i in range(24))


def conway_delta() -> Perm:
    """x -> x^3/9 on squares, 9 x^3 on non-squares, fixing 0 and infinity."""
    squares = {(x * x) % P for x in range(1, P)}

    def f(i: int) -> int:
        if i in (INF, 0):
            return i
        return (pow(i, 3, P) * _inv(9)) % P if i in squares else (9 * pow(i, 3, P)) % P
    return tuple(f(i) for i in range(24))


def m24_generators() -> list[Perm]:
    """s: x+1, t: 2x, u: -1/x (they generate PSL(2,23)) and Conway's delta: together, M24."""
    return [mobius(1, 1, 0, 1), mobius(2, 0, 0, 1), mobius(0, P - 1, 1, 0), conway_delta()]


def cycle_shape(perm: Perm) -> dict[int, int]:
    seen: set[int] = set()
    out: dict[int, int] = {}
    for i in range(len(perm)):
        if i in seen:
            continue
        j, length = i, 0
        while j not in seen:
            seen.add(j)
            j = perm[j]
            length += 1
        out[length] = out.get(length, 0) + 1
    return dict(sorted(out.items()))


def power(perm: Perm, k: int) -> Perm:
    q = tuple(range(len(perm)))
    for _ in range(k):
        q = tuple(perm[i] for i in q)
    return q


# ---------------------------------------------------------------------------------------------
# Integer lattices


def _int_row_reduce(m) -> tuple[list[list[int]], list[list[int]], int]:
    """Unimodular U with U m = H in row echelon form; returns (H, U, rank)."""
    mm = [list(map(int, r)) for r in m]
    n, cols = len(mm), len(mm[0])
    u = [[int(i == j) for j in range(n)] for i in range(n)]
    r = 0
    for c in range(cols):
        while True:
            nz = [i for i in range(r, n) if mm[i][c] != 0]
            if not nz:
                break
            p = min(nz, key=lambda i: abs(mm[i][c]))
            mm[r], mm[p] = mm[p], mm[r]
            u[r], u[p] = u[p], u[r]
            done = True
            for i in range(r + 1, n):
                if mm[i][c]:
                    q = mm[i][c] // mm[r][c]
                    mm[i] = [a - q * b for a, b in zip(mm[i], mm[r], strict=True)]
                    u[i] = [a - q * b for a, b in zip(u[i], u[r], strict=True)]
                    if mm[i][c]:
                        done = False
            if done:
                break
        if any(mm[i][c] for i in range(r, n)):
            r += 1
        if r == n:
            break
    return mm, u, r


def leech_basis() -> np.ndarray:
    """24 x 24 integer basis (object dtype) of the Leech lattice in scaled coordinates."""
    gens = [2 * np.array(row, dtype=np.int64) for row in golay_basis()]
    for i in range(1, 24):
        for sign in (1, -1):
            e = np.zeros(24, dtype=np.int64)
            e[0], e[i] = 4, 4 * sign
            gens.append(e)
    v = np.ones(24, dtype=np.int64)
    v[0] = -3
    gens.append(v)
    h, _, r = _int_row_reduce(np.array(gens))
    assert r == 24
    return np.array(h[:24], dtype=object)


def gram(basis: np.ndarray) -> np.ndarray:
    g = basis.dot(basis.T)
    assert all(int(x) % 8 == 0 for x in g.flatten())
    return g // 8


def _perm_matrix(perm: Perm) -> np.ndarray:
    m = np.zeros((24, 24), dtype=object)
    for i in range(24):
        m[i, perm[i]] = 1
    return m


def fixed_sublattice(basis: np.ndarray, perm: Perm) -> np.ndarray:
    """Basis (rows) of the sublattice fixed by the coordinate permutation."""
    m = basis.dot(_perm_matrix(perm)) - basis
    _, u, r = _int_row_reduce(m)
    return np.array(u[r:], dtype=object).dot(basis)


def lift_order_doubles(basis: np.ndarray, perm: Perm, order: int) -> bool:
    """Standard lift has order 2n iff <a, g^{n/2} a> is odd for some a (n even); checked on a
    basis, which suffices because the cross terms are even."""
    if order % 2:
        return False
    half = _perm_matrix(power(perm, order // 2))
    diag = (basis.dot(half).dot(basis.T) // 8).diagonal()
    return any(int(x) % 2 for x in diag)


LLL_DELTA = Fraction(99, 100)


def lll_gram(g, delta: Fraction = LLL_DELTA) -> tuple[list[list[int]], list[list[Fraction]]]:
    """Exact LLL on a Gram matrix. Returns (T, T g T^t)."""
    n = len(g)
    gg = [[Fraction(x) for x in row] for row in g]
    t = [[Fraction(int(i == j)) for j in range(n)] for i in range(n)]

    def gso():
        mu = [[Fraction(0)] * n for _ in range(n)]
        bn = [Fraction(0)] * n
        for i in range(n):
            for j in range(i):
                mu[i][j] = (gg[i][j] - sum(mu[j][k] * mu[i][k] * bn[k] for k in range(j))) / bn[j]
            bn[i] = gg[i][i] - sum(mu[i][k] ** 2 * bn[k] for k in range(i))
        return mu, bn

    def rowop(i: int, j: int, q: int) -> None:
        t[i] = [a - q * b for a, b in zip(t[i], t[j], strict=True)]
        for k in range(n):
            gg[i][k] -= q * gg[j][k]
        for k in range(n):
            gg[k][i] -= q * gg[k][j]

    def swap(i: int, j: int) -> None:
        t[i], t[j] = t[j], t[i]
        gg[i], gg[j] = gg[j], gg[i]
        for row in gg:
            row[i], row[j] = row[j], row[i]

    k = 1
    while k < n:
        mu, bn = gso()
        for j in range(k - 1, -1, -1):
            q = round(mu[k][j])
            if q:
                rowop(k, j, q)
                mu, bn = gso()
        if bn[k] >= (delta - mu[k][k - 1] ** 2) * bn[k - 1]:
            k += 1
        else:
            swap(k, k - 1)
            k = max(k - 1, 1)
    return [[int(x) for x in row] for row in t], gg


def short_vectors(gram_q, bound: float, center=None) -> list[list[int]]:
    """Integer z with (z - center)^T G (z - center) <= bound (Fincke-Pohst; G reduced)."""
    r = len(gram_q)
    h = np.array([[float(x) for x in row] for row in gram_q])
    rr = np.linalg.cholesky(h).T.tolist()
    z0 = [0.0] * r if center is None else [float(t) for t in center]
    out: list[list[int]] = []
    z = [0] * r
    bnd = bound + 1e-9

    def rec(i: int, partial: float) -> None:
        s = sum(rr[i][j] * (z[j] - z0[j]) for j in range(i + 1, r))
        rad = bnd - partial
        if rad < 0:
            return
        span = np.sqrt(rad) / abs(rr[i][i])
        c = z0[i] - s / rr[i][i]
        for zi in range(int(np.ceil(c - span)), int(np.floor(c + span)) + 1):
            z[i] = zi
            val = (rr[i][i] * (zi - z0[i]) + s) ** 2
            if i == 0:
                if partial + val <= bnd:
                    out.append(list(z))
            else:
                rec(i - 1, partial + val)
        z[i] = 0

    rec(r - 1, 0.0)
    return out


def short_vectors_exact(gram, bound, center=None) -> list[list[int]]:
    """Integer vectors in a shifted rational ellipsoid via exact LDL enumeration."""
    form = [[Fraction(str(value)) for value in row] for row in gram]
    rank = len(form)
    lower = [[Fraction(0)] * rank for _ in range(rank)]
    diagonal = [Fraction(0)] * rank
    for i, row in enumerate(form):
        for j in range(i):
            cross = sum(lower[i][k] * lower[j][k] * diagonal[k] for k in range(j))
            lower[i][j] = (row[j] - cross) / diagonal[j]
        diagonal[i] = row[i] - sum(lower[i][j] ** 2 * diagonal[j] for j in range(i))
        if diagonal[i] <= 0:
            raise ValueError("the ellipsoid must have positive-definite Gram form")
        lower[i][i] = Fraction(1)

    shift = [Fraction(0)] * rank if center is None else [Fraction(str(x)) for x in center]
    coordinates = [0] * rank
    shifted = [Fraction(0)] * rank
    out = []

    def recurse(i, remaining):
        if i < 0:
            out.append(coordinates.copy())
            return
        offset = sum(lower[j][i] * shifted[j] for j in range(i + 1, rank)) - shift[i]
        a, b = offset.numerator, offset.denominator
        radius = isqrt((remaining * b**2) // diagonal[i])
        minimum = -((radius + a) // b)
        maximum = (radius - a) // b
        for z in range(minimum, maximum + 1):
            coordinates[i] = z
            shifted[i] = z - shift[i]
            recurse(i - 1, remaining - diagonal[i] * (z + offset) ** 2)

    cutoff = Fraction(str(bound))
    if cutoff >= 0:
        recurse(rank - 1, cutoff)
    return out
