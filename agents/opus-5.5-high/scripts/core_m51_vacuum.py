# ruff: noqa: E501, E741
r"""CORE-23, point 2: D = 0 for the whole group and F = 0 with a polynomial superpotential of any order  (R11140-R11159)."""
import numpy as np
from core_level2_vacuum import joiners
from scipy.optimize import least_squares


class Flat:
    """Points z = B.x (Standard Model singlets, `off` fields zero) with D = 0 and all F_x = 0, W = sum of coefficient x product; need: more lists whose sum |z|^2 must be one or more."""

    def __init__(self, m, off=(), W=None, need=()):
        self.m, self.off, Z, N = m, list(off), m.Z, m.zero
        self.at = {x: i for i, x in enumerate(N)}
        b = Z.singlets(m.A, m.B, N)
        if self.off:
            _, s, vh = np.linalg.svd(b[[self.at[x] for x in self.off]])
            b = b @ vh[int((s > 1e-9).sum()):].T
        self.b, n, P = b, len(N), m.M.P
        D = []
        for mv in Z.move:
            q = np.zeros((n, n))
            for i, j, s in mv.tolist():
                if i in self.at and j in self.at:
                    q[self.at[j], self.at[i]] += s
            if q.any():
                D.append(b.T @ q @ b)
        self.D = np.array(D)
        U = np.linalg.svd(P, full_matrices=False)
        U = U[2][U[1] > 1e-6]
        self.H = np.array([b.T @ np.diag(P[N] @ u) @ b for u in U])
        self.J = np.array([b.T @ np.diag([float(x in j) for x in N]) @ b for j in [*joiners(m.M, N, m.A, m.B), *need]])
        self.want = -U @ P.sum(0)
        self.set(W or {})

    def set(self, W):
        self.W = [(c, [self.at[x] for x in t]) for t, c in W.items()]

    def F(self, z):
        f = np.zeros(len(z), complex)
        for c, t in self.W:
            for k in range(len(t)):
                f[t[k]] += c * np.prod(z[t[:k] + t[k + 1:]])
        return f

    def hess(self, z):
        h = np.zeros((len(z), len(z)), complex)
        for c, t in self.W:
            for k in range(len(t)):
                for l in range(len(t)):
                    if k != l:
                        h[t[k], t[l]] += c * np.prod(z[[t[a] for a in range(len(t)) if a not in (k, l)]])
        return h

    def _parts(self, x):
        r = self.b.shape[1]
        return x[:r] + 1j * x[r:]

    def res(self, x):
        w = self._parts(x)
        h = ((self.H @ w) @ w.conj()).real - self.want
        j = np.minimum(((self.J @ w) @ w.conj()).real - 1, 0)
        d, f = (self.D @ w) @ w.conj(), self.F(self.b @ w)
        return np.r_[h, j, d.real, d.imag, f.real, f.imag]

    def jac(self, x):
        w = self._parts(x)
        a, c = 2 * (self.H @ w), 2 * (self.J @ w)
        c[((self.J @ w) @ w.conj()).real > 1] = 0
        p, q = np.swapaxes(self.D, 1, 2) @ w.conj(), self.D @ w
        dr, di = p + q, 1j * (p - q)
        f = self.hess(self.b @ w) @ self.b
        return np.vstack([np.c_[a.real, a.imag], np.c_[c.real, c.imag], np.c_[dr.real, di.real], np.c_[dr.imag, di.imag], np.c_[f.real, -f.imag], np.c_[f.imag, f.real]])

    def solve(self, tries=6, seed=0, start=None, scale=.5):
        """(z on all fields, violation / (sum |z|^2)^2)."""
        g, best, r = np.random.default_rng(seed), None, self.b.shape[1]
        for k in range(tries):
            if start is not None and k == 0:
                w = self.b.T @ start[self.m.zero]
                x0 = np.r_[w.real, w.imag]
            else:
                x0 = g.normal(size=2 * r) * scale
            q = least_squares(self.res, x0, self.jac, method="trf" if len(self.want) + 2 * len(self.D) + 2 * len(self.at) < 2 * r else "lm", xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=500)
            if best is None or q.cost < best.cost:
                best = q
            if best.cost < 1e-22:
                break
        z = np.zeros(len(self.m.M.P), complex)
        z[self.m.zero] = self.b @ self._parts(best.x)
        return z, 2 * best.cost / (np.abs(z)**2).sum()**2
