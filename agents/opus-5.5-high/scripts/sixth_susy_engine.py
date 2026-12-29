# ruff: noqa: E501, E741
r"""Supersymmetric D = 4 strings: right turn (1/6, 1/6, 1/3) with its supersymmetric lift, one generator, E6 point, no left turn  (task sixth-susy)

Same shifts V as in turn_theorem_e6four.py (6V in L, V^2 in Z/3); only the sign (-1)^F is dropped: s = (0, 1/6, 1/6, -1/3).
The right turn is written as the shift x = rho/6 of E6, so every vertex of every sector is an exponential with left momentum p, right momentum k and bosonised spin r.
chirals(): all left-handed chiral multiplets as (sector, p, k, h): h = the H-momentum of the scalar, sum(h) = 1.   A cubic term of W exists exactly when
    sum p = 0,   sum k = 0,   sum h = (1, 1, 1)
(two fermions and one scalar in the pictures -1/2, -1/2, -1: no picture changing, only exponentials, so the three-point function is a sign times g).
"""
import functools

import numpy as np
from nosusy_e6_engine import Left, combine, vec
from turn_theorem_spectrum import CASES, TOL, String

CASES["susy6"] = ("E6", 6, [0, 1 / 6, 1 / 6, -1 / 3], CASES["z6i"][3])
ST = String("susy6", np.zeros((3, 8)))
RIGHT = [[(c, k, r, b, e, -(k @ ST.x) - r @ ST.s) for c, k, r, b, e in ST.right(a)] for a in range(6)]
FLOW = np.array([-.5, .5, .5, .5])


def sector(L, V, V2, a, only):
    """[(p, k, r)] massless states with left oscillators off."""
    rows, out = {}, []
    for c, k, r, b, e, ph in RIGHT[a]:
        assert e > -TOL or not b or a, "untwisted"
        if abs(e) < TOL and only(b, r):
            rows.setdefault((c, round(36 * ph) % 36 / 36), []).append((k, r))
    for (c, ph), rr in rows.items():
        for w, j in L.star:
            if j == c:
                p, pv = combine(L, V, w, a, 2.)
                t = pv + ph - a * V2 / 2
                p = p[np.abs(t - np.round(t)) < 1e-5]
                out += [(x, *y) for x in p for y in rr]
    return out


def norm2(L, V):
    v = vec(L, V)
    return float(v @ v) - ST.x @ ST.x - ST.s @ ST.s


def gauge(L, V):
    return np.array([p for p, _, r in sector(L, V, norm2(L, V), 0, lambda b, r: b and abs(r[0]) > .6) if r[0] > 0]).reshape(-1, L.off[-1])


def chirals(L, V):
    V2, out = norm2(L, V), []
    for a in range(6):
        for p, k, r in sector(L, V, V2, a, lambda b, r: not b and r[0] > 0):
            h = r + FLOW
            if a == 0 and h[1:].sum() > 2.9:                            # gaugino
                continue
            assert abs(h[1:].sum() - 1) < TOL and abs(h[0]) < TOL and abs(h @ h - r @ r) < TOL, (a, r)
            out.append((a, p, k, h[1:]))
    return out


@functools.lru_cache(None)
def left(name):
    return Left(name)


def shifts_e8():
    """All V on E8 + E8 + E6 up to the Weyl groups, the exchange of the E8 and the symmetries of E6 (rotations and conjugation)."""
    from nosusy_e6_engine import comp
    from nosusy_e6_list import moves
    A, X = comp("E8")[4], comp("E6")[4]
    a, x = np.array([v @ v for _, v, _ in A]), np.array([v @ v for _, v, _ in X])
    rot, con = moves("E6")
    small = [m for m in range(len(X)) if m == min(min(r[m], r[con[m]]) for r in rot)]
    out = []
    for i in range(len(A)):
        for j in range(i, len(A)):
            z = 3 * (a[i] + a[j] + x[small])
            out += [(i, j, small[m]) for m in np.flatnonzero(np.abs(z - np.round(z)) < 1e-5)]
    return out


def cubics(ch):
    """All unordered triples (i, j, l) of multiplet components with a cubic term."""
    key = lambda p, k, h: tuple(np.round(np.r_[p, k, h] * 72).astype(int).tolist())   # noqa: E731
    at = {}
    for i, (_, p, k, h) in enumerate(ch):
        at.setdefault(key(p, k, h), []).append(i)
    P = np.array([np.r_[p, k, h] for _, p, k, h in ch])
    goal = np.r_[np.zeros(P.shape[1] - 3), 1, 1, 1]
    out = []
    n0 = P.shape[1]
    H = P[:, n0 - 3:]
    for i in range(len(P)):
        for j in range(i, len(P)):
            if (H[i] + H[j]).max() > 1 + 1e-6:
                continue
            q = goal - P[i] - P[j]
            if abs(q[:n0 - 11] @ q[:n0 - 11] - 2) > 1e-4:                  # k has eight numbers
                continue
            for l in at.get(tuple(np.round(q * 72).astype(int).tolist()), []):
                if l >= j:
                    out.append((i, j, l))
    return out
