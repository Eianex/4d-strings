# ruff: noqa: E501
"""core-exists2: does M50-26 still meet the list of the law with the sentences of 31 December?

Uses the string as defined in core_review23.py (row 26 of the stored list); no new string, no scan.
  long      (S'): a field on a fixed piece of a longer and longer calm string, in each kind of sector
  weights   lowest total weight of a remainder field that is not a number (row 11, row 4)
  row13     the W, N, b and the charge sums BEFORE weak breaking (all values off)
  inside    order of magnitude of one loop at the string energy for 1/alpha = 25
Usage: python core_exists2.py        (a few seconds, one process)
"""
import itertools
from collections import Counter

import core_review23 as C
import numpy as np

W3 = np.exp(2j * np.pi / 3)


def turned(theta, w, s, ell, cross=False):
    """<V(s) V*(0)> on a ring of length ell, V = exp(ipX) of weight w = p^2/2 on one chiral plane.

    theta: 1 (not turned) or 3 (third of a turn).  cross: V* replaced by the turned copy of V*.
    Normalised so that the line gives s^(-2w).
    """
    z = np.exp(2j * np.pi * s / ell)
    scale = (2 * np.pi / ell) ** (2 * w)
    if theta == 1:
        return abs(scale * (1 - z) ** (-2 * w))
    x = z ** (1 / 3)
    val = 3 ** (-3 * w) * scale           # 3^(3w): one-point constant of each V, squared
    for k in range(3):
        power = 2 * w if (k + cross) % 3 == 0 else -w       # p.(turned p) = -p^2/2
        val = val * abs(1 - W3 ** k * x) ** (-power)
    return abs(val)


def long():
    print("(S') two fields a distance 1 apart on a ring of length ell; the line gives 1")
    print("  ell | not turned | third of a turn | copy turned (line: 0) | spin current, sector R / NS")
    w = 1.0
    for ell in (10, 100, 1000, 10000):
        # psi psi in NS: 1/(2 sin(x/2)); in R: cot(x/2)/2; the current squares them
        x = 2 * np.pi / ell
        ratio = np.cos(x / 2) ** 2
        print(f"  {ell:6d} | {turned(1, w, 1, ell):.6f} | {turned(3, w, 1, ell):.6f} |"
              f" {turned(3, w, 1, ell, True):.1e} | {ratio:.6f}")


def plane(l2, top):
    """(k, W) of a hexagonal torus plane with shortest winding |W|^2 = 2 l2, B = 0: Gram data."""
    e = np.sqrt(2 * l2) * np.array([[1, 0], [-.5, 3 ** .5 / 2]])
    d = np.linalg.inv(e).T
    r = range(-top, top + 1)
    return e, d, list(itertools.product(r, r))


def weights():
    """Lowest weights of fields exp(i p X) of the untwisted sector.

    First plane with the line, L^2 = l2.  The charge P may be anything: this bounds from below.
    A field of weights (h, b): h = (P^2 + pL^2)/2, b = pR^2/2, so h + b >= (k^2 + W^2/4) >= 0,
    zero only for k = W = P = 0, that is, the number 1.  k is shifted by the line in thirds.
    """
    print("lowest h + b of a field with momentum, winding or charge (0 would be position-like)")
    for l2 in (2.0, 3.0):
        e, d, r = plane(l2, 3)
        ks = [(np.array(n) + np.array(s)) @ d for n in r
              for s in ((0, 0), (1 / 3, 1 / 3), (2 / 3, 2 / 3))]
        # with a shifted k the charge P is not zero and adds at least 1
        k0 = min(k @ k for k in ((np.array(n) @ d) for n in r) if k @ k > 1e-9)
        kshift = min(k @ k + 1 for k in ks)
        win = min((np.array(n) @ e) @ (np.array(n) @ e) / 4 for n in r if any(n))
        print(f"  L^2 = {l2}: pure momentum {k0:.3f}; with charge at least {kshift:.3f};"
              f" pure winding {win:.3f}")


def row13():
    st = C.m50().build()
    u, bad, big = C.anomalies(st)
    f = C.left_handed(st)
    w = tuple(int(C.U * a) for a in C.WEAK)
    print("values off: W among the massless forces:",
          any(x and h == C.U and p == w and s == (0, 0) for x, p, h, s, *_ in st.states))
    n, b, dbl, k3, k2 = 0, 0, 0, 0, 0
    for (p, _), c in f.items():
        d = tuple(int(x) for x in (C.COLOUR @ np.array(p)) // C.U)
        t = int(C.WEAK @ np.array(p)) // C.U
        dbl += c * (t == 1)
        k3 += c * bool(any(d))
        k2 += c * (abs(t) == 1)
        if d == (1, 0):
            b += c
            n += c * (t == 1)
        if d == (0, 1):
            b -= c
            n -= c * (t == 1)
    print(f"N = {n}, b = {b}, weak doublets of one hand = {dbl} (even: no global obstruction)")
    print(f"sums of three charges: largest {big:.3f}; left after the two-index field {bad:.1e};"
          f" largest sum of one charge {np.abs(u).max():.0f}")
    weak, col = C.WEAK, C.COLOUR[0]
    ps = np.array([k[0] for k in f]) / C.U
    cs = np.array(list(f.values()))
    tl = u / 12
    for name, v in (("weak^2", weak), ("colour^2", col)):
        lhs = (cs * (ps @ v) ** 2) @ ps
        # u.t / 12 for the direction itself is zero (simple force)
        rhs = tl * (v @ v) + 2 * (tl @ v) * v
        print(f"  {name} x any one charge: largest {np.abs(lhs).max():.3f}, unpaid {np.abs(lhs - rhs).max():.1e}")
    sc = Counter()
    for x, p, h, _, c, _ in st.states:
        if x and h == 0:
            sc["weak"] += c * (abs(int(weak @ np.array(p)) // C.U) == 1)
            sc["colour"] += c * bool(any(C.COLOUR @ np.array(p)))
    return dict(k3=k3, k2=k2, sc=sc)


def inside(m):
    """alpha/(4 pi) x sum of indices x copies below M_s = 1/sqrt(alpha').  1/alpha = V/(3 g_s^2)."""
    alpha = 1 / 25
    # T of a Weyl triplet or doublet = 1/2; weights of the loop: 2/3 Weyl, 1/3 complex scalar, 11/3 force
    t2 = m["k2"] / 4 * 2 / 3 + m["sc"]["weak"] / 2 / 4 / 1 * 1 / 3 + 11 / 3 * 2
    t3 = m["k3"] / 6 * 2 / 3 + m["sc"]["colour"] / 2 / 6 * 1 / 3 + 11 / 3 * 3
    print(f"sum of loop weights taken all with the same sign: weak {t2:.1f}, colour {t3:.1f}")
    print("L^2 of the planes | cells V/3 | g_s | copies below M_s | loop: weak, colour (M_s) |"
          " g_s^2")
    for ls in ((2., 1., 1.), (2., 2., 2.), (2.914, 2.914, 2.914)):
        v = np.prod(ls) * (3 ** .5 / 2) ** 3 / 3
        copies = 1 + np.prod(ls) * 3 ** 1.5 * np.pi ** 3 / 48 / 3
        gs = (v * alpha) ** .5
        a = alpha / (4 * np.pi) * copies
        print(f"  {ls} | {v:.2f} | {gs:.2f} | {copies:.0f} | {a * t2:.2f}, {a * t3:.2f} | {gs * gs:.3f}")


if __name__ == "__main__":
    long()
    weights()
    inside(row13())
