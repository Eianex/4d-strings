# ruff: noqa: E501, E741
r"""Signs of the cubic couplings from the covariant lattice  (task sixth-susy)

Fermion vertex f = (p; k; spin 1/2, 1/2; h - 1/2 (1,1,1); ghost -1/2), scalar vertex b = (p; k; 0, 0; h; ghost -1).  All live in one integral lattice with product p.p' - k.k' - r.r' + q q'.
Cocycle eps(a, b) = (-1)^B(a, b), B bilinear with B(a, b) + B(b, a) = a.b + a^2 b^2 mod 2.   The second spin is (-1/2, -1/2) in the amplitude: a sign for every i alone, dropped.   <f_i f_j b_l> = eps(f_i, f_j) eps(f_i + f_j, b_l) times one constant.
"""
import numpy as np
from asym_planes_scan import basis


class Cocycle:
    def __init__(self, M, seed=0):
        n = len(M.ch)
        self.F = np.c_[M.P, M.k, np.full((n, 2), .5), M.h - .5, np.full(n, -.5)]
        self.b = np.c_[M.P, M.k, np.zeros((n, 2)), M.h, -np.ones(n)]
        self.d = np.r_[np.ones(M.P.shape[1]), -np.ones(8 + 5), 1.]
        R = np.c_[M.g, np.zeros((len(M.g), 14))]
        self.E = basis(np.vstack([self.F, self.b, R]))
        self.inv = np.linalg.pinv(self.E)
        G = (self.E * self.d) @ self.E.T
        assert np.abs(G - np.round(G)).max() < 1e-5, "lattice not integral"
        G = np.round(G).astype(int)
        o = np.diag(G)
        self.B = np.tril(G + np.outer(o, o), -1) % 2
        self.f, self.s, self.r = (self.co(x) for x in (self.F, self.b, R))

    def co(self, x):
        y = x @ self.inv
        z = np.round(y).astype(int)
        assert np.abs(y - z).max(initial=0) < 1e-4
        return z

    def eps(self, a, b):
        return 1 - 2 * ((a @ self.B % 2 * b).sum(-1) % 2)

    def cubic(self, i, j, l):
        """Sign of <f_i f_j b_l>; arrays of indices of chirals."""
        a, b = self.f[i], self.f[j]
        return self.eps(a, b) * self.eps(a + b, self.s[l])


def invariance(M, C, n=6):
    """Largest violation of E_alpha W = 0 over n simple roots of the unbroken group, for couplings f f b: a test of filter and signs together."""
    key = lambda x: tuple(np.round(360 * x).astype(int).tolist())    # noqa: E731
    at = {key(x): i for i, x in enumerate(M.X)}
    assert len(at) == len(M.X)
    goal, worst, count = np.r_[np.zeros(M.X.shape[1] - 3), 1, 1, 1], 0, 0
    roots = np.vstack([s for _, s in M.al])[:n]
    for al in roots:
        a = np.r_[al, np.zeros(11)]
        ca = C.co(np.r_[al, np.zeros(14)][None])[0]
        up = np.array([at.get(key(x + a), -1) for x in M.X])
        low = [i for i in range(len(up)) if up[i] >= 0]
        for i in low[:12]:
            for j in range(len(M.X)):
                l = at.get(key(goal - a - M.X[i] - M.X[j]))
                if l is None:
                    continue
                t = C.eps(ca, C.f[i]) * C.cubic(up[i], j, l)
                if up[j] >= 0:
                    t += C.eps(ca, C.f[j]) * C.cubic(i, up[j], l)
                if up[l] >= 0:
                    t += C.eps(ca, C.s[l]) * C.cubic(i, j, up[l])
                worst, count = max(worst, abs(int(t))), count + 1
    return worst, count
