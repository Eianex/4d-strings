# ruff: noqa: E501, E741
r"""The right-moving symmetry that the picture-changing rule of sixth_susy_orders.py leaves out  (task sixth-shifts)

1. centraliser of the turn (1/6, 1/6, -1/3) in W(E6): 72 elements; every element with its angles on the planes; no element of order 2 or 3 outside the powers of the turn keeps the supercharge.
2. phi = (0, 1/3, 0) written as the shift beta / 3 in the basis where the turn is rho / 6.  Check: three commuting normal elements of E6 (one for every plane) exist with only the roots of the right classes: plane 1: 6 roots, plane 2: 5, plane 3: 6.
3. fine rule: a picture change in plane a adds one of these roots only (before: 14, 14, 13).
Run: python FILE            (one minute)
"""
import itertools
from collections import Counter

import numpy as np
from sixth_shifts_rclass import BETA
from sixth_susy_engine import ST

R = ST.Lx.R
HT = np.round(6 * R @ ST.x).astype(int) % 6
CH = np.round(R @ BETA).astype(int) % 3
PLANE = [np.flatnonzero((HT == h) & (CH == c)) for h, c in ((1, 0), (1, 1), (4, 0))]
assert [len(p) for p in PLANE] == [6, 5, 6]


def ints(v):
    return np.round(72 * np.asarray(v)).astype(int)


class Fine:
    """sum h = (1, 1, 1) + d and sum k = - (d_a roots of plane a)."""

    def __init__(self):
        self.memo = {(0, 0, 0): {(0,) * 8}}

    def get(self, d):
        if d not in self.memo:
            a = next(i for i in range(3) if d[i])
            low = self.get(tuple(x - (i == a) for i, x in enumerate(d)))
            S = ints(R[PLANE[a]])
            self.memo[d] = {tuple((np.array(x) + r).tolist()) for x in low for r in S}
        return self.memo[d]

    def ok(self, k, h):
        d = np.array(h) - 72
        if (d < 0).any() or (d % 72).any():
            return False
        return tuple((-np.array(k)).tolist()) in self.get(tuple(int(x) for x in d // 72))


FINE = Fine()


def centraliser():
    S = ST.Lx.S
    C = np.round(S @ S.T).astype(int)
    gens = []
    for i in range(6):
        M = np.eye(6, dtype=int)
        M[:, i] -= C[:, i]
        gens.append(M)
    G = {np.eye(6, dtype=int).tobytes(): np.eye(6, dtype=int)}
    new = list(G.values())
    while new:
        nn = []
        for A in new:
            for g in gens:
                B = A @ g
                if B.tobytes() not in G:
                    G[B.tobytes()] = B
                    nn.append(B)
        new = nn
    W = np.array(list(G.values()))
    want = np.round(np.polymul(np.polymul([1, -1, 1], [1, -1, 1]), [1, 1, 1]))
    th = next(M for M in W[np.trace(W, axis1=1, axis2=2) == 1] if np.allclose(np.poly(M), want))
    ev, U = np.linalg.eig(th.T.astype(float))
    p3, E = U[:, np.argmin(abs(ev - np.exp(-2j * np.pi / 3)))], U[:, abs(ev - np.exp(2j * np.pi / 6)) < 1e-6]
    out = Counter()
    for M in (M for M in W if (M @ th == th @ M).all()):
        i = np.argmax(abs(p3))
        c = int(round(np.angle((M.T @ p3)[i] / p3[i]) / 2 / np.pi % 1 * 12)) % 12
        e = np.linalg.eigvals(np.linalg.lstsq(E, M.T @ E, rcond=None)[0])
        a, b = sorted(int(x) % 12 for x in np.round(np.angle(e) / 2 / np.pi % 1 * 12))
        order = next(n for n in range(1, 13) if not n * a % 12 and not n * b % 12 and not n * c % 12)
        out[order, (a, b, c), (a + b + c) % 12] += 1
    return len(W), out


def commuting(seed=1):
    """Residual of the best normal commuting triple with the roots PLANE only (zero: it exists)."""
    from scipy.optimize import least_squares
    S, n = ST.Lx.S, len(R)
    co = np.round(R @ np.linalg.pinv(S)).astype(int)
    G = np.round(S @ S.T).astype(int)
    eps = 1 - 2 * ((co @ (np.tril(G, -1) + np.diag(np.diag(G) // 2)) @ co.T) % 2)
    at = {tuple(c): i for i, c in enumerate(co)}
    T = np.array([[at.get(tuple(a + b), -1) for b in co] for a in co])
    neg = np.array([at[tuple(-c)] for c in co])
    I, J = np.nonzero(T >= 0)

    def br(u, v):
        out = np.zeros(8 + n, complex)
        np.add.at(out, 8 + T[I, J], eps[I, J] * u[I] * v[J])
        out[:8] = ((eps[np.arange(n), neg] * u * v[neg])[:, None] * R).sum(0)
        return out

    def dag(u):
        w = np.zeros(n, complex)
        w[neg] = eps[neg, np.arange(n)] * np.conj(u)
        return w

    def full(y):
        out, o = [], 0
        for s in PLANE:
            v = np.zeros(n, complex)
            v[s] = y[o:o + len(s)] + 1j * y[o + len(s):o + 2 * len(s)]
            o += 2 * len(s)
            out.append(v)
        return out

    def f(y):
        v = full(y)
        d = [dag(u) for u in v]
        r = [br(v[i], d[j]) for i, j in itertools.product(range(3), repeat=2)] + [br(v[i], v[j]) for i, j in ((0, 1), (0, 2), (1, 2))]
        r = np.concatenate(r)
        return np.r_[r.real, r.imag, [(abs(u)**2).sum() - 1 for u in v]]
    z = least_squares(f, np.random.default_rng(seed).normal(size=2 * sum(len(s) for s in PLANE)) * .4, xtol=1e-15, ftol=1e-15, gtol=1e-15)
    return float(np.abs(z.fun).max())


if __name__ == "__main__":
    n, c = centraliser()
    print("W(E6)", n, "centraliser", sum(c.values()))
    for (o, a, w), m in sorted(c.items()):
        print("order", o, "angles / 12", a, "W turns by", w, "/ 12: ", m)
    print("supersymmetric elements of order 2 or 3:", [k[1] for k in c if k[2] == 0 and k[0] in (2, 3)])
    print("commuting triple, residual", commuting())
