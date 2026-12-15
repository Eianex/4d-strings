"""R128: smallest positive even lattice carrying the strong R046 channel.

The strong channel (R046, "sector minima"): a positive even lattice L with dual M = L*, a
grading k: M -> Z_6 that vanishes on L, and weights h(x) = x^2 / 2 such that the lightest
non-zero weights in the label classes {1, 5}, {2, 4} and {3} are exactly 1/6, 1/3 and 1/2, with
p (class 1, weight 1/6) and q (class 2, weight 1/3) orthogonal, so that -p - q is the class-3
partner of weight 1/2 (the R039 trio).

We work with M in a basis and its Gram matrix G, scaled to the integral matrix H = e * G, where
e is a multiple of 6 such that e * M ⊂ L (the exponent of L*/L divides e). Then

* L = M* is even and integral  <=>  e * H^{-1} is an even integral matrix;
* a grading is a vector c in (Z/6)^r (the labels of the basis vectors); it vanishes on L iff
  (e/6) * H^{-1} c is integral;
* a vector x (coordinates) has weight x.H.x / (2e), so the class thresholds are
  x.H.x >= e/3 (classes 1, 5), >= 2e/3 (classes 2, 4) and >= e (class 3).

Rank-four search (exact, complete for a given e): span(p, q) is saturated in M (any rational
point of it reduced mod Z p + Z q is lighter than every threshold and lands in class 0, which
would make k(p) or k(q) zero), so M has a basis (p, q, v3, v4) with v3, v4 a Lagrange-reduced
basis of the projection of M orthogonal to p and q, size-reduced against p and q. The
determinant bound comes from |L*/L| >= 6 (the grading is onto Z_6).

Only the primes 2 and 3 (owner direction, MANDATE section 4): e = 2^a 3^b.
"""

from __future__ import annotations

import itertools
import math
from fractions import Fraction

import numpy as np
import sympy as sp


def short_vectors(h: sp.Matrix, bound: int) -> list[tuple[tuple[int, ...], int]]:
    """All non-zero x with x.H.x <= bound (coefficient box from the inverse Gram matrix)."""
    r = h.shape[0]
    hi = h.inv()
    lim = [math.isqrt(int(bound * hi[i, i])) + 1 for i in range(r)]
    hn = np.array(h.tolist(), dtype=np.int64)
    out = []
    for x in itertools.product(*[range(-m, m + 1) for m in lim]):
        v = np.array(x, dtype=np.int64)
        n = int(v @ hn @ v)
        if 0 < n <= bound:
            out.append((x, n))
    return out


def is_dual_even(h: sp.Matrix, e: int) -> bool:
    """L = M* even integral: e H^{-1} has integer entries and an even diagonal."""
    g = e * h.inv()
    return all(x.q == 1 for x in g) and all(g[i, i] % 2 == 0 for i in range(h.shape[0]))


def gradings(h: sp.Matrix, e: int, fixed: tuple[int, ...] = ()) -> list[tuple[int, ...]]:
    """Labels c of the basis vectors (first ones fixed) with k = c.x vanishing on L = M*."""
    r = h.shape[0]
    hi = sp.Rational(e, 6) * h.inv()
    out = []
    for tail in itertools.product(range(6), repeat=r - len(fixed)):
        c = sp.Matrix(list(fixed) + list(tail))
        if all(x.q == 1 for x in hi * c):
            out.append(tuple(int(v) for v in c))
    return out


def class_minima(sv, c: tuple[int, ...]) -> dict[int, int]:
    """Lightest x.H.x in each class {1,5} -> 1, {2,4} -> 2, {3} -> 3 (conjugates counted)."""
    best: dict[int, int] = {}
    for x, n in sv:
        k = sum(a * b for a, b in zip(c, x, strict=True)) % 6
        k = min(k, 6 - k)
        if k and (k not in best or n < best[k]):
            best[k] = n
    return best


def strong_channel(h: sp.Matrix, e: int, c: tuple[int, ...], sv=None) -> bool:
    """R046 sector minima 1/6, 1/3, 1/2 and an orthogonal trio p (class 1), q (class 2)."""
    if sv is None:
        sv = short_vectors(h, e)
    target = {1: e // 3, 2: 2 * e // 3, 3: e}
    if class_minima(sv, c) != target:
        return False
    hn = np.array(h.tolist(), dtype=np.int64)

    def lab(x):
        return sum(a * b for a, b in zip(c, x, strict=True)) % 6

    ps = [np.array(x) for x, n in sv if n == target[1] and lab(x) == 1]
    qs = [np.array(x) for x, n in sv if n == target[2] and lab(x) == 2]
    return any(int(p @ hn @ q) == 0 for p in ps for q in qs)


def r046_rank_six() -> tuple[sp.Matrix, int]:
    """Positive control: R046's rank-six lattice (even-sum part of Z e + Z^3 with e^2 = 3, plus
    A2), returned as (H, e) for its dual M with the smallest admissible e."""
    d = sp.diag(3, 1, 1, 1)
    basis = sp.Matrix([[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]])
    l1 = basis * d * basis.T
    a2 = sp.Matrix([[2, -1], [-1, 2]])
    gram_l = sp.diag(l1, a2)
    g = gram_l.inv()
    e = 6
    while not all((e * x).q == 1 for x in g):
        e += 6
    return e * g, e


def rank4_search(e: int, detl_min: int = 6) -> tuple[int, list]:
    """Complete search over rank-4 M with exponent dividing e (see module docstring).
    Returns (number of admissible lattices M examined, list of (H, c) with the strong channel)."""
    pn, qn = e // 3, 2 * e // 3
    amax, bmax = pn // 2, qn // 2
    deth_max = e ** 4 // detl_min
    detp_max = Fraction(deth_max, pn * qn)
    lag = Fraction(4, 3) * detp_max  # p11 * p22 <= (4/3) det for a Lagrange-reduced 2x2 form
    seen = 0
    found = []
    for a3, a4 in itertools.product(range(0, amax + 1), range(-amax, amax + 1)):
        for b3, b4 in itertools.product(range(-bmax, bmax + 1), repeat=2):
            c33 = Fraction(a3 * a3, pn) + Fraction(b3 * b3, qn)
            c44 = Fraction(a4 * a4, pn) + Fraction(b4 * b4, qn)
            c34 = Fraction(a3 * a4, pn) + Fraction(b3 * b4, qn)
            h33 = math.floor(c33) + 1
            while (p11 := h33 - c33) * p11 <= lag:
                h44 = math.ceil(c44 + p11)
                while (p22 := h44 - c44) * p11 <= lag:
                    lo = math.ceil(c34 - p11 / 2)
                    hi_ = math.floor(c34 + p11 / 2)
                    for h34 in range(lo, hi_ + 1):
                        p12 = h34 - c34
                        dp = p11 * p22 - p12 * p12
                        if dp <= 0 or dp > detp_max:
                            continue
                        dh = pn * qn * dp
                        if dh.denominator != 1 or e ** 4 % int(dh):
                            continue
                        h = sp.Matrix([[pn, 0, a3, a4], [0, qn, b3, b4],
                                       [a3, b3, h33, h34], [a4, b4, h34, h44]])
                        if not is_dual_even(h, e):
                            continue
                        seen += 1
                        cs = gradings(h, e, fixed=(1, 2))
                        if not cs:
                            continue
                        sv = short_vectors(h, e)
                        for c in cs:
                            if strong_channel(h, e, c, sv):
                                found.append((h, c))
                    h44 += 1
                h33 += 1
    return seen, found
