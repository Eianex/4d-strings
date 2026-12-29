# ruff: noqa: E501, E741
r"""One added shift of order 3 on a string of the lattices N(A4^6) - A2 and N(A5^4 D4) - A2: list of classes  (task one-heavy-lowky, step 2)

Structure as in sixth_shifts_engine.py: every shift that commutes with the turn is left moving, delta = l / 3, l in L.  A left shift sees only the left momentum p: two copies with the same p (they differ in the right momentum) are kept together or removed together.
Only classes that keep colour and weak whole (l.root in 3 Z).  This module gives orbits() for components with fifths and sixths.
"""
import itertools
from functools import lru_cache

import numpy as np
import sixth_lattices_engine as Q
import sixth_shifts_engine as S
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

E = Q.E
D = 180
for f in ("comp", "lattice", "vec"):                                    # the functions with the new components
    setattr(S, f, getattr(E, f))


def code(t, x, n):
    c = D * (x @ np.linalg.pinv(E.comp(t)[1]))
    z = np.round(c)
    assert np.abs(c - z).max() < 1e-4
    return z.astype(np.int64) % (D * n)


@lru_cache(None)
def orbits(t, i, g, n, keep=()):
    """[(representative, size)] of W(stabiliser of V) on (class g) / n (root lattice), with x.root in n Z for the roots to keep."""
    s, w = E.comp(t)[1], E.lattice(t, g)
    w0 = w[(w * w).sum(1).argmin()]
    X = np.array(list(itertools.product(range(n), repeat=len(s)))) @ s + w0
    for r in keep:
        q = X @ np.array(r)
        X = X[np.abs(q / n - np.round(q / n)) < 1e-6]
    if not len(X):
        return []
    B = (D * n) ** np.arange(len(s))
    k = code(t, X, n) @ B
    at = {int(a): j for j, a in enumerate(k)}
    R, V = E.comp(t)[0], E.comp(t)[4][i][1]
    q = R @ V if len(R) else np.zeros(0)
    lab, I, J = np.arange(len(X)), [], []
    for a in R[np.abs(q - np.round(q)) < 1e-6] if len(R) else ():
        m = np.array([at.get(int(z), -1) for z in code(t, X - np.outer(X @ a, a), n) @ B])
        I.append(np.flatnonzero(m >= 0))
        J.append(m[m >= 0])
    if I:
        I, J = np.concatenate(I), np.concatenate(J)
        _, lab = connected_components(coo_matrix((np.ones(len(I)), (I, J)), shape=(len(X),) * 2), directed=False)
    return [(X[np.flatnonzero(lab == l)[0]], int((lab == l).sum())) for l in np.unique(lab)]


def classes(L, V, keep, n=3):
    """All l (delta = l / n), one for each class up to reflections that fix V."""
    v, out = E.vec(L, V), []
    ks = [tuple(tuple(r[L.off[c]:L.off[c + 1]].tolist()) for r in keep if np.abs(r[L.off[c]:L.off[c + 1]]).max() > 1e-6) for c in range(len(L.types))]
    for w in sorted(L.words):
        Z = [orbits(t, V[c], g, n, ks[c]) for c, (t, g) in enumerate(zip(L.types, w, strict=True))]
        if not all(Z):
            continue
        a, b0, b1 = np.zeros((1, 0), int), np.zeros(1), np.zeros(1)
        for c, z in enumerate(Z):
            x = np.array([y[0] for y in z])
            i, j = (y.ravel() for y in np.meshgrid(np.arange(len(a)), np.arange(len(z)), indexing="ij"))
            a, b0, b1 = np.c_[a[i], j], b0[i] + (x * x).sum(1)[j] / n, b1[i] + 6 * (x @ v[L.off[c]:L.off[c + 1]])[j] / n
        ok = (np.abs(b0 / 2 - np.round(b0 / 2)) < 1e-5) & (np.abs(b1 - np.round(b1)) < 1e-5)
        out += [np.concatenate([Z[c][j][0] for c, j in enumerate(r)]) for r in a[ok]]
    return np.array(out)


def dual(L, d, n):
    for g in S.generators(L):
        for s in (1, -1):
            if round(s * n * (g @ d)) % n == 1:
                return s * g
    raise ValueError("d is trivial")


S.dual = dual


UNIT = 1080                                                             # sixth_shifts_engine rounds shifts to 1/216, which is wrong with fifths


@lru_cache(20000)
def near(t, g, s):
    """(vectors of class g + s with norm <= 2, norms); s in units 1/UNIT."""
    s = np.array(s) / UNIT
    m = E.comp(t)[1]
    s = s - np.round(np.linalg.pinv(m).T @ s) @ m
    for _ in range(20):
        x = E.lattice(t, 0) + s
        y = x[(x * x).sum(1).argmin()]
        if y @ y > s @ s - 1e-9:
            break
        s = y
    x = E.lattice(t, g) + s
    n = (x * x).sum(1)
    return x[n < 2 + 1e-6], n[n < 2 + 1e-6]


class Child(S.Shifted):
    def coset(self, w, a, b):
        L, s = self.L, a * self.v + b * self.d
        out, no = np.zeros((1, 0)), np.zeros(1)
        for c, (t, g) in enumerate(zip(L.types, w, strict=True)):
            x, n = near(t, g, tuple(np.round(UNIT * s[L.off[c]:L.off[c + 1]]).astype(int).tolist()))
            i, j = np.nonzero(no[:, None] + n[None] < 2 + 1e-6)
            out, no = np.hstack([out[i], x[j]]), no[i] + n[j]
            if not len(no):
                return np.zeros((0, L.off[-1]))
        p = out[np.abs(no - 2) < 1e-6]
        if self.n > 1:
            q = p @ self.d - a * (self.v @ self.d)
            p = p[np.abs(q - np.round(q)) < 1e-5]
        return p
