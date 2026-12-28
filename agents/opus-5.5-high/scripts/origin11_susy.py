# ruff: noqa: E501, E731, E741
r"""Exact test of the end of the four-letter ray (task origin-11, step 1), supersymmetric truncation.

World-sheet supercharge of the (0,2) family J_i = x_i^2 + l (monomial) in the free-boson description of l = 0 (right side in the Ramond sector):
  Q = sum_a (exp(i sqrt3 X_a))_0 + g sum_i oint exp(i p_i X_L + i R_i X_R),   {Q, Q^+} = 3 (Lbar0 - c/24).
A neutral field of weights (h, h) is a state of R charge -c/6 with {Q, Q^+} = 3 h; the identity is a zero mode.  States are kept with L0 <= cut.
Compared with origin11_truncated.py (bosonic Hamiltonian) the ultraviolet divergences cancel and no scale has to be fixed.
"""
import sys

import numpy as np
from origin11_truncated import S3, Fock, Ray
from scipy.sparse.linalg import LinearOperator, eigsh


class Susy(Ray):
    def __init__(self, name, cut, spin=0, shift=None):
        """spin = hbar - h of the states kept (left level <= cut); shift = (sqrt3 left, sqrt3 right) Neveu-Schwarz charges of a sector."""
        super().__init__(name, cut)
        n, self.spin = self.n, spin
        self.FR = Fock(n, int(cut + 1e-9) + spin)
        self.gp = [-x for x in self.g]
        self.s = np.r_[np.zeros(n), -np.ones(n) / 2]
        if shift is not None:
            self.s = self.s + np.array(shift, float)
        h = self.lvl(np.zeros(2 * n))
        self.h0h = h[0] - h[1]  # spin of the sector
        ops = [*[(o, False) for o in self.gp], *[(o, True) for o in self.v]]
        self.q = [(tuple(int(x) for x in o), d) for o, d in ops]
        self.sp = [self.space(c) for c in (-1, 0, 1)]
        self.maps = [self.charge(self.sp[i], self.sp[i + 1]) for i in (0, 1)]

    def lvl(self, a):
        x = np.array(a) + self.s
        return (x[:self.n] @ x[:self.n]) / 6, (x[self.n:] @ x[self.n:]) / 6 - self.n / 24

    def space(self, c):
        """Momenta a = sum n_i v_i + sum m_j gp_j with sum n + sum m = c; blocks (left level, right level) with equal weights <= cut."""
        out, N = {}, 0
        start = tuple(c * np.array(self.q[0][0]))
        seen, new = {start}, [start]
        o = [np.array(x) for x, _ in self.q]
        steps = [x - y for x in o for y in o if (x != y).any()]
        lim = self.cut + 3.01 + 2 * abs(c) + self.spin
        while new:
            nx = []
            for a in new:
                for t in steps:
                    b = tuple(int(x) for x in np.array(a) + t)
                    if b not in seen and max(self.lvl(b)) < lim:
                        seen.add(b)
                        nx.append(b)
            new = nx
        for a in sorted(seen):
            hl, hr = self.lvl(a)
            if max(hl, hr - self.spin) > self.cut + 1e-6:
                continue
            d = round(hl - hr - self.h0h)
            assert abs(hl - hr - self.h0h - d) < 1e-6, (a, hl, hr)
            for nl in range(int(self.cut - hl + 1e-6) + 1):
                nr = nl + d + self.spin
                if nr >= 0:
                    sh = (self.F.dim[nl], self.FR.dim[nr])
                    out.setdefault(a, []).append((N, nl, nr, sh))
                    N += sh[0] * sh[1]
        return out, N

    def charge(self, A, B):
        n, terms = self.n, []
        A, B = A[0], B[0]
        for o, deform in self.q:
            pl, pr = tuple(np.round(self.fr @ np.array(o[:n]) / S3, 12)), tuple(np.round(np.array(o[n:]) / S3, 12))
            for a, la in A.items():
                b = tuple(x + y for x, y in zip(a, o, strict=True))
                if b not in B:
                    continue
                e = self.eps(o, a)
                for x in la:
                    for y in B[b]:
                        if deform:
                            terms.append((x, y, True, self.F.vertex(y[1], x[1], pl).astype(np.float64), e * self.FR.vertex(y[2], x[2], pr)))
                        elif x[1] == y[1]:
                            terms.append((x, y, False, None, e * self.FR.vertex(y[2], x[2], pr)))
        return terms

    def apply(self, k, g, x, dag=False):
        out = np.zeros(self.sp[k if dag else k + 1][1], dtype=np.result_type(x, type(g)))
        for a, b, d, L, R in self.maps[k]:
            na, nb = a[3][0] * a[3][1], b[3][0] * b[3][1]
            if dag:
                Y = x[b[0]:b[0] + nb].reshape(b[3]) @ R
                out[a[0]:a[0] + na] += (np.conj(g) * (L.T @ Y) if d else Y).ravel()
            else:
                X = x[a[0]:a[0] + na].reshape(a[3]) @ R.T
                out[b[0]:b[0] + nb] += (g * (L @ X) if d else X).ravel()
        return out

    def ham(self, g, x):
        r = self.apply(1, g, self.apply(1, g, x), True)
        if self.sp[0][1]:
            r = r + self.apply(0, g, self.apply(0, g, x, True))
        return r / 3

    def levels(self, g, k=8, tol=1e-7, vec=False):
        g = complex(g) if abs(np.imag(g)) > 1e-14 else float(np.real(g))
        N = self.sp[1][1]
        if N < 500:
            m = np.array([self.ham(g, r) for r in np.eye(N, dtype=type(g))]).T
            return np.linalg.eigvalsh(m)[:k]
        A = LinearOperator((N, N), matvec=lambda x: self.ham(g, x.ravel()), dtype=type(g))
        v0 = np.random.default_rng(1).normal(size=N).astype(type(g))
        return np.sort(eigsh(A, k=k, which="SA", tol=tol, v0=v0, ncv=max(4 * k, 40), return_eigenvectors=False))


if __name__ == "__main__":
    name, cut, ph = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
    r = Susy(name, cut)
    print(name, "cut", cut, "states", [s[1] for s in r.sp], "terms", [len(m) for m in r.maps], flush=True)
    for x in sys.argv[4].split(","):
        e = r.levels(float(x) * np.exp(2j * np.pi * ph))
        print(f"|g| {float(x):.3f}", np.round(e, 5), "ratios", np.round((e[1:] - e[0]) / (e[1] - e[0]), 3), flush=True)
