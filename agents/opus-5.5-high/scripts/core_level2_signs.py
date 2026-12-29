# ruff: noqa: E501
r"""CORE-15: exact signs of the cubic terms of a string of core_families_h, and D = 0, F = 0 at cubic order solved with the whole gauge group  (R10980-R10999).

Every vertex is an exponential of an integral lattice (left charge, right momentum, H-momentum, ghost), so every cubic term is g times a sign (cocycle, as in m30_values.py).  Test: E_root W = 0 for every root.
Neutral values: only Standard Model singlets (killed by the diagonal colour and weak generators), not every state of zero weight."""
import numpy as np
from core_families import comps
from m30_values import integer_basis
from scipy.optimize import least_squares


class Signed:
    def __init__(self, S, M, cu):
        self.M, self.cu, n = M, np.array(cu), len(M.P)
        self.roots = S.roots()
        lam = np.hstack([M.P, M.k, M.h, np.ones((n, 1))])
        rt = np.hstack([self.roots, np.zeros((len(self.roots), 12))])
        met = np.diag(np.r_[np.ones(24), -np.ones(11), 1.])
        c, b = integer_basis(np.vstack([lam, rt]))
        G = b @ met @ b.T
        assert np.abs(G - G.round()).max() < 1e-5, "fields are not mutually local"
        G = G.round().astype(np.int64)
        assert (np.diag(G) % 2 == 0).all()
        self.form = np.tril(G, -1) + np.diag(np.diag(G) // 2)
        self.cf, self.cr = c[:n], c[n:]
        f = self.cf
        self.sign = np.array([self.eps(f[i], f[j]) * self.eps(f[i], f[k]) * self.eps(f[j], f[k]) for i, j, k in self.cu])
        key = {tuple(x): i for i, x in enumerate(f)}
        self.move = []                                                     # E_root: (from, to, sign)
        for a in self.cr:
            m = [(i, key[tuple(x + a)], self.eps(a, x)) for i, x in enumerate(f) if tuple(x + a) in key]
            self.move.append(np.array(m, int).reshape(-1, 3))

    def eps(self, a, b):
        return 1 - 2 * int(a @ self.form @ b % 2)

    def check(self):
        """Largest violation of E_root W = 0 at a random point."""
        z, bad = np.random.default_rng(0).normal(size=len(self.cf)), 0
        F = self.F(z)
        for m in self.move:
            bad = max(bad, abs((F[m[:, 1]] * m[:, 2] * z[m[:, 0]]).sum()))
        return bad

    def F(self, z):
        t, out = self.cu, np.zeros(len(self.cf), complex)
        for a, b, c in ((0, 1, 2), (1, 0, 2), (2, 0, 1)):
            np.add.at(out, t[:, a], self.sign * z[t[:, b]] * z[t[:, c]])
        return out

    def D(self, z):
        w = np.abs(z)**2
        off = [(z[m[:, 1]].conj() * m[:, 2] * z[m[:, 0]]).sum() for m in self.move if len(m)]
        return w @ self.M.P, np.array(off)

    def singlets(self, A, B, zero):
        """Orthonormal basis (columns) of the states in `zero` killed by the diagonal colour and weak generators; relative sign of the two copies = +1 by a choice of phases."""
        n, R, out = len(self.cf), self.roots, []
        at = lambda y: int(np.abs(R - y).sum(1).argmin())   # noqa: E731
        for sg in (1, -1):
            for vs in ([a[0] for a in A], [a[1] for a in A], list(B)):
                E = np.zeros((n, len(zero)))
                for v in vs:
                    for i, j, s in self.move[at(sg * v)]:
                        if i in zero:
                            E[j, zero.index(i)] += s
                out.append(E)
        _, s, vh = np.linalg.svd(np.vstack(out))
        return vh[int((s > 1e-9).sum()):].T

    def solve(self, zero, basis, fixed, seed=0, tries=20, T=None, cubic=True):
        """Values z = basis.x with D = F = 0.  fixed: lists of fields whose total |z|^2 is one or more.  Returns (z, V) of the best point."""
        r = basis.shape[1]
        best = None
        T = np.zeros(24) if T is None else T
        g = np.random.default_rng(seed)
        pos = {x: i for i, x in enumerate(zero)}
        n = len(zero)
        # quadratic maps on the zero-weight states: F_x = z.A_x.z, D_root = z+.B_root.z, D_Cartan
        Fs, Ds = {}, []
        for (i, j, k), s in zip(self.cu.tolist(), self.sign, strict=True):
            for x, a, b in ((i, j, k), (j, i, k), (k, i, j)):
                if a in pos and b in pos:
                    q = Fs.setdefault(x, np.zeros((n, n)))
                    q[pos[a], pos[b]] += s / 2
                    q[pos[b], pos[a]] += s / 2
        for m in self.move:
            q = np.zeros((n, n))
            for i, j, s in m:
                if i in pos and j in pos:
                    q[pos[j], pos[i]] += s
            if q.any():
                Ds.append(q)
        Fs = np.array([basis.T @ q @ basis for q in Fs.values()]).reshape(-1, r, r)
        Fs = Fs[:len(Fs) * cubic]
        Fs = Fs[np.abs(Fs).max((1, 2), initial=0) > 1e-9]
        Ds = np.array([basis.T @ q @ basis for q in Ds]).reshape(-1, r, r)
        U = np.linalg.svd(self.M.P, full_matrices=False)
        U = U[2][U[1] > 1e-6]
        Hs = np.array([basis.T @ np.diag(self.M.P[zero] @ u) @ basis for u in U])
        Ns = np.array([basis.T @ np.diag([float(x in q) for x in zero]) @ basis for q in fixed]).reshape(-1, r, r)
        sym = np.concatenate([Hs, Ns])
        off = np.r_[U @ T, -np.ones(len(fixed))]
        nh = len(Hs)
        floor = lambda v: np.r_[v[:nh], np.minimum(v[nh:], 0)]              # noqa: E731   |z|^2 of each list: one or more
        def point(x):
            z = np.zeros(len(self.cf), complex)
            z[zero] = basis @ (x[:r] + 1j * x[r:])
            return z
        def res(x):
            w = x[:r] + 1j * x[r:]
            f, d = (Fs @ w) @ w, (Ds @ w) @ w.conj()
            return np.r_[floor(((sym @ w) @ w.conj()).real + off), d.real, d.imag, f.real, f.imag, np.zeros(2 * r)]
        def jac(x):
            w = x[:r] + 1j * x[r:]
            s = 2 * (sym @ w)
            s[nh:][((Ns @ w) @ w.conj()).real > 1] = 0
            f = 2 * (Fs @ w)
            p, q = np.swapaxes(Ds, 1, 2) @ w.conj(), Ds @ w                  # d (w+ B w) = (B^T w*) dw + (B w) dw*
            dr, di = p + q, 1j * (p - q)
            return np.vstack([np.c_[s.real, s.imag], np.c_[dr.real, di.real], np.c_[dr.imag, di.imag], np.c_[f.real, -f.imag], np.c_[f.imag, f.real], np.zeros((2 * r, 2 * r))])
        for _ in range(tries):
            q = least_squares(res, g.normal(size=2 * r) * .5, jac, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
            if best is None or q.cost < best[1]:
                best = point(q.x), q.cost
            if best[1] < 1e-24:
                break
        return best

    def broken(self, z):
        """(rank of the Cartan charges broken, dimension of the unbroken gauge algebra) at z."""
        n = len(self.cf)
        cols = [self.M.P[:, a] * z for a in range(24)]
        for m in self.move:
            v = np.zeros(n, complex)
            np.add.at(v, m[:, 1], m[:, 2] * z[m[:, 0]])
            cols.append(v)
        X = np.array(cols).T
        s = np.linalg.svd(np.vstack([X.real, X.imag]) if False else X, compute_uv=False)
        return int((s > 1e-7).sum()), 22 + len(self.roots) - int((s > 1e-7).sum())


def factors(S):
    return comps(S.roots())
