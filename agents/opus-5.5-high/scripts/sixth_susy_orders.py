# ruff: noqa: E501, E741
r"""Couplings with more fields in a clean vacuum: exact necessary rule of the right side  (task sixth-susy, step 3)

A term of n fields needs n - 3 picture changes.  One of them in plane a lowers h_a by one and adds a root alpha of the right E6 with alpha.x = s_a mod 1, x = rho/6, s = (1/6, 1/6, -1/3): heights 1 mod 6 for planes 1, 2 and -2 mod 6 for plane 3.
So:  sum p = 0,  sum h = (1, 1, 1) + d with d >= 0,  sum k = - (d1 + d2 roots of the first class + d3 of the second).   Necessary; the size of the coefficient is not computed ("allowed").
"""
import itertools

import numpy as np
from sixth_susy_engine import ST

_R = ST.Lx.R
_HT = np.round(6 * _R @ ST.x).astype(int)
CLASS = (_R[_HT % 6 == 1], _R[_HT % 6 == 4])
assert (len(CLASS[0]), len(CLASS[1])) == (14, 13)


def ints(v):
    return np.round(72 * np.asarray(v)).astype(int)


class Reach:
    def __init__(self):
        self.memo = {(0, 0): {(0,) * 8}}

    def get(self, a, b):
        if (a, b) not in self.memo:
            c, base = (0, self.get(a - 1, b)) if a else (1, self.get(a, b - 1))
            R = ints(CLASS[c])
            self.memo[a, b] = {tuple((np.array(x) + r).tolist()) for x in base for r in R}
        return self.memo[a, b]

    def ok(self, k, h):
        """k, h: integer sums (units 1/72) of all fields."""
        d = np.array(h) - 72
        if (d < 0).any() or (d % 72).any():
            return False
        d = d // 72
        return tuple((-np.array(k)).tolist()) in self.get(int(d[0] + d[1]), int(d[2]))


REACH = Reach()


class Orders:
    """All products of fields that are on, up to `top` of them."""

    def __init__(self, M, on, top=4):
        self.M, self.on = M, list(on)
        self.n = M.P.shape[1]
        self.X = ints(M.X)
        # the full D-flat direction allows every field several times
        self.sums = {}
        for m in range(top + 1):
            for c in itertools.combinations_with_replacement(self.on, m):
                v = self.X[list(c)].sum(0) if m else np.zeros(self.X.shape[1], int)
                self.sums.setdefault(tuple(v[:self.n].tolist()), []).append((m, c, v))

    def least(self, fields, exclude_zero=False):
        """Least number of vevs of an allowed term fields x (on)^m, or None."""
        v = self.X[list(fields)].sum(0)
        best = None
        for m, c, w in self.sums.get(tuple((-v[:self.n]).tolist()), []):
            if best is not None and m >= best[0] or len(fields) + m < 3:
                continue
            u = v + w
            if REACH.ok(u[self.n:self.n + 8], u[self.n + 8:]):
                best = m, c
        return best

    def table(self, A, B, extra=()):
        T = np.full((len(A), len(B)), -1)
        for i, a in enumerate(A):
            for j, b in enumerate(B):
                z = self.least((a, b, *extra))
                if z:
                    T[i, j] = z[0]
        return T

    def f_terms(self, fields):
        """Fields X with an allowed term X (on)^m, with the least m: F_X = 0 is not automatic there."""
        return {int(x): self.least((x,)) for x in fields if self.least((x,))}

    def violations(self, fields):
        """All products (on)^m that sit in some F_X."""
        out = {}
        for x in fields:
            v = self.X[x]
            for m, c, w in self.sums.get(tuple((-v[:self.n]).tolist()), []):
                if m > 1 and frozenset(c) not in out and REACH.ok((v + w)[self.n:self.n + 8], (v + w)[self.n + 8:]):
                    out[frozenset(c)] = int(x), c
        return out


def terms(M, N, n):
    """All allowed products of n fields of the list N (positions in N, repetition allowed): the superpotential of the neutral fields at that order."""
    a, b = n // 2, n - n // 2
    X, w = ints(M.X[N]), M.P.shape[1]
    r = np.random.default_rng(0).integers(1, 2**40, size=w)              # hash of the left charge, checked afterwards
    A, B = (np.array(list(itertools.combinations_with_replacement(range(len(N)), m))) for m in (a, b))
    SA, SB = X[A].sum(1), X[B].sum(1)
    ha, hb = SA[:, :w] @ r, -(SB[:, :w] @ r)
    o = np.argsort(hb)
    lo, hi = np.searchsorted(hb[o], ha, "left"), np.searchsorted(hb[o], ha, "right")
    out = set()
    for i in np.flatnonzero(hi > lo):
        for j in o[lo[i]:hi[i]]:
            if A[i][-1] > B[j][0]:                                       # every multiset once
                continue
            v = SA[i] + SB[j]
            if not v[:w].any() and REACH.ok(v[w:w + 8], v[w + 8:]):
                out.add((*A[i].tolist(), *B[j].tolist()))
    return sorted(out)


def exact(O, fields, top=30, strip=None, cost=None):
    """Least number of values for which fields x (on)^m passes the whole rule, by an integer programme over the values and the 27 roots of the picture changes; None if there is none up to `top`.
    cost: weights of the values; then the exponents of the cheapest product are returned."""
    from scipy.optimize import Bounds, LinearConstraint, milp
    M, on, n = O.M, O.on, O.n
    f = M.X[list(fields)].sum(0)
    if strip is not None:
        f = np.r_[f[:n] @ strip, f[n:]]
    U = np.linalg.svd(M.P, full_matrices=False)
    U = U[2][U[1] > 1e-6]
    R = np.vstack(CLASS)
    a, b = len(on), len(R)
    A = np.vstack([np.c_[U @ M.P[on].T, np.zeros((len(U), b))],
                   np.c_[M.k[on].T, R.T],
                   np.r_[M.h[on][:, 0] + M.h[on][:, 1], -np.ones(14), np.zeros(13)][None],
                   np.r_[M.h[on][:, 2], np.zeros(14), -np.ones(13)][None]])
    r = np.r_[-U @ f[:n], -f[n:n + 8], 2 - f[n + 8] - f[n + 9], 1 - f[n + 10]]
    A2 = np.c_[M.h[on].T, np.zeros((3, b))]                             # each plane: at least one, whole steps follow from the class
    e = 1e-5
    c = np.r_[np.ones(a), np.zeros(b)]
    z = milp(c if cost is None else np.r_[cost, np.zeros(b)], constraints=[LinearConstraint(A, r - e, r + e), LinearConstraint(A2, 1 - f[n + 8:] - e, np.inf), LinearConstraint(c[None], max(0, 3 - len(fields)), top)], integrality=np.ones(a + b), bounds=Bounds(0, top), options={"time_limit": 20})
    if z.x is None:
        return None
    return int(round(z.fun)) if cost is None else np.round(z.x[:a]).astype(int)
