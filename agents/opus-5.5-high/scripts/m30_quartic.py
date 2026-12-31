# ruff: noqa: E501, E741
"""Exact four-field coefficients of the superpotential of M30 (task m30-couplings).

All vertices are exponentials after conjugating the right turn to the shift rho/6.  The picture change
needs dZ_a: in this frame it is a sum over E6 roots, dZ_a = sum c_alpha E_alpha.  Z_1, Z_2 span a Cartan
subspace of the degree 1 part of E6 (heights 1 mod 6), Z_3 commutes with them in degree -2.  All such
choices are conjugated by the degree 0 group, which only rotates the copies of equal charges.
lambda = sum over roots of int d^2z z^a (1-z)^b conj(...), in closed form with Gamma functions.
W = g C phi^3 + g^2 sqrt(alpha') lambda / (2 pi) phi^4 (normalisation of higher_couplings_amplitude.py).
"""

import itertools

import m30_engine as eng
import mpmath as mp
import numpy as np
from m30_values import Values, integer_basis


class Quartic:
    def __init__(self, s: Values, seed=0):
        self.s = s
        n = len(s.P)
        self.np = NP = s.P.shape[1]                                    # left numbers
        z = np.zeros

        def row(P=None, q=None, sp=(0, 0), h=(0, 0, 0), g=0.0):
            return np.r_[z(NP) if P is None else P, z(6) if q is None else q, sp, h, g]
        self.R = np.vstack([eng.short(eng.S6, z(6), 2 + 1e-7)])
        self.R = self.R[np.abs((self.R**2).sum(1) - 2) < 1e-6]
        self.ht = np.round(self.R @ eng.RHO).astype(int)
        self.fp = np.array([row(s.P[i], s.q[i], (.5, .5), s.H[i] - .5, -.5) for i in range(n)])
        self.fm = np.array([row(s.P[i], s.q[i], (-.5, -.5), s.H[i] - .5, -.5) for i in range(n)])
        self.b1 = np.array([row(s.P[i], s.q[i], h=s.H[i], g=-1) for i in range(n)])
        self.d = np.r_[np.ones(NP), -np.ones(11), 1.0]
        self.pc = [(a, r, row(q=self.R[r], h=-np.eye(3)[a], g=1)) for a in range(3) for r in range(72) if (self.ht[r] - (1, 1, -2)[a]) % 6 == 0]
        # E6 roots written with their height along plane 1 and the ghost: local with all vertices
        rr = np.array([row(q=x, h=(-y, 0, 0), g=y) for x, y in zip(self.R, self.ht, strict=True)])
        nul = row(h=(-6, 0, 0), g=6)
        base = [row(h=(h - np.eye(3)[a][0], *(-np.eye(3)[a][1:])), g=1 - h) for a, h in ((0, 1), (1, 1), (2, -2))]
        gg = np.array([row(P=x) for x in s.gauge])
        allv = np.vstack([self.fp, self.fm, self.b1, np.array([x[2] for x in self.pc]), rr, gg, nul, *base])
        c, b = integer_basis(allv)
        G = (b * self.d) @ b.T
        assert np.abs(G - G.round()).max() < 1e-5, "vertices not mutually local"
        G = G.round().astype(np.int64)
        o = np.diag(G)
        self.B = np.tril(G + np.outer(o, o), -1) % 2
        self.B += np.diag((o * (o + 1) // 2) % 2)                      # bosons: eps(a, a) = (-1)^(a.a/2)
        self.pinv = np.linalg.pinv(b)
        self.cR = self.co(rr)
        self.cG = self.co(gg)
        self.dz(seed)
        # dZ_a in terms of the vertices of the picture change: v = u_alpha + base_a + n * nul
        cn, cb = self.co(nul)[0], [self.co(x)[0] for x in base]
        self.C = {}
        self.cv = {}
        for a, r, v in self.pc:
            n = ((1, 1, -2)[a] - self.ht[r]) // 6
            assert np.abs(rr[r] + base[a] + n * nul - v).max() < 1e-6
            self.C[a, r] = self.c[a, r] * self.eps(self.cR[r], cb[a] + n * cn) * self.eps(cb[a], n * cn)
            self.cv[a, r] = self.co(v)[0]
        self.check_dz()

    def check_dz(self):
        """The three dZ commute with each other and with the conjugates; the two-point matrix is one."""
        worst = 0
        for a, b in itertools.product(range(3), repeat=2):
            for conj in (0, 1):
                if a == b and not conj:
                    continue
                tot = {}
                for (x, r), c in self.C.items():
                    for (y, t), d in self.C.items():
                        if x != a or y != b:
                            continue
                        w = self.R[r] + (1 - 2 * conj) * self.R[t]
                        if w @ w < 2 + 1e-6:
                            z = c * (d.conjugate() if conj else d) * self.eps(self.cv[x, r], self.cv[y, t])
                            k = tuple(np.round(w * 1000).astype(int).tolist())
                            tot[k] = tot.get(k, 0) + z
                if conj:                                               # Cartan part: sum |c|^2 alpha is the moment map
                    z0 = tot.pop((0,) * 6, 0)
                    worst = max(worst, abs(abs(z0) - (a == b)), np.abs(sum(np.abs(self.C[a, r])**2 * self.R[r] for (x, r) in self.C if x == a)).max())
                worst = max([worst, *(abs(z) for z in tot.values())])
        self.dz_error = worst
        assert worst < 1e-8, worst

    def co(self, x):
        y = np.atleast_2d(x) @ self.pinv
        assert np.abs(y - y.round()).max() < 1e-4
        return y.round().astype(np.int64)

    def eps(self, a, b):
        return 1 - 2 * int(a @ self.B @ b % 2)

    def adjoint(self):
        """ad matrices of the 72 root vectors on (Cartan 6, roots 72)."""
        R, n = self.R, 72
        ip = np.round(R @ R.T).astype(int)
        at = {tuple(np.round(r * 1000).astype(int) + 0): i for i, r in enumerate(np.round(R, 6) + 0.0)}
        ad = np.zeros((n, 78, 78))
        for i in range(n):
            ad[i, 6 + i, :6] = -R[i]
            for j in range(n):
                if ip[i, j] == -1:
                    k = at.get(tuple(np.round(np.round(R[i] + R[j], 6) * 1000).astype(int) + 0))
                    if k is None:
                        k = int(np.abs(R - R[i] - R[j]).sum(1).argmin())
                    ad[i, 6 + k, 6 + j] = self.eps(self.cR[i], self.cR[j])
                elif ip[i, j] == -2:
                    ad[i, :6, 6 + j] = R[i] * self.eps(self.cR[i], self.cR[j])
        return ad

    def dz(self, seed):
        """Coefficients c[a, root] of the three dZ_a, unit norm."""
        ad = self.adjoint()
        for i, j in itertools.product(range(0, 72, 7), range(0, 72, 5)):   # Jacobi
            k = int(np.abs(self.R - self.R[i] - self.R[j]).sum(1).argmin())
            if np.abs(self.R[k] - self.R[i] - self.R[j]).max() < 1e-6:
                assert np.abs(ad[i] @ ad[j] - ad[j] @ ad[i] - self.eps(self.cR[i], self.cR[j]) * ad[k]).max() < 1e-9
        g1 = np.flatnonzero((self.ht - 1) % 6 == 0)
        g2 = np.flatnonzero((self.ht + 2) % 6 == 0)
        rng = np.random.default_rng(seed)
        x = np.zeros(72, complex)
        x[g1] = rng.normal(size=len(g1)) + 1j * rng.normal(size=len(g1))
        x *= 2.5 / np.linalg.norm(x)
        A = lambda v: np.tensordot(v, ad, 1)                            # noqa: E731
        for _ in range(20000):                                         # steepest descent on the orbit: x -> x - t [ [x, x+], x ]
            a = A(x)
            m = a @ a.conj().T - a.conj().T @ a
            if np.abs(m).max() < 1e-13:
                break
            y = m @ np.r_[np.zeros(6), x]
            x = x - 0.02 * y[6:]
            x *= 2.5 / np.linalg.norm(x)
        assert np.abs(m).max() < 1e-9, np.abs(m).max()
        x /= np.linalg.norm(x)
        a = A(x)
        out = np.zeros((3, 72), complex)

        def centre(idx):
            _, w, vh = np.linalg.svd(a[:, 6 + idx])
            k = vh[int((w > 1e-8).sum()):].conj()
            v = np.zeros((len(k), 72), complex)
            v[:, idx] = k
            return v
        c1, c2 = centre(g1), centre(g2)
        assert len(c1) == 2 and len(c2) == 1, (len(c1), len(c2))
        out[0], out[1], out[2] = c1[0], c1[1], c2[0]
        for u, v in itertools.combinations(range(3), 2):
            for p in (A(out[v]), A(out[v]).conj().T):
                assert np.abs(A(out[u]) @ p - p @ A(out[u])).max() < 1e-9
        self.c = out

    def lam(self, i, j, k, m):
        """Coefficient with fermions i, j, boson k in picture -1 and boson m in picture 0; also True if a channel has a massless exchange.

        WARNING (build-steps, 31 December 2026): if the coefficient is zero and there is a massless pole, 1e-16 times
        infinity can come back as a false 1.150 pi or 2.301 pi in some orders of the fields.  Use build_steps.lam.
        """
        s, NP = self.s, self.np
        if np.abs(s.P[[i, j, k, m]].sum(0)).max() > 1e-6:
            return 0.0, False
        dh = s.H[[i, j, k, m]].sum(0) - 1
        a = np.flatnonzero(np.abs(dh - 1) < 1e-6)
        if len(a) != 1 or abs(dh.sum() - 1) > 1e-6 or np.abs(dh).sum() > 1 + 1e-6:
            return 0.0, False
        a = int(a[0])
        need = -s.q[[i, j, k, m]].sum(0)
        tot, pole = 0, False
        for aa, r, v in self.pc:
            if aa != a or np.abs(self.R[r] - need).max() > 1e-6:
                continue
            # power of conj(w - z_m) between the picture change and b_m: minus the lattice product
            e4 = -float((v * self.d) @ self.b1[m])
            if e4 > 1e-6:
                continue
            assert abs(e4) < 1e-6, e4
            V = [self.fp[i], self.fm[j], self.b1[k], self.b1[m] + v]
            C = [self.co(x)[0] for x in V]
            sg = self.eps(self.co(v)[0], self.co(self.b1[m])[0]) * self.eps(C[0], C[1]) * self.eps(C[0] + C[1], C[2]) * self.eps(C[0] + C[1] + C[2], C[3])
            L = lambda x, y, V=V: float(V[x][:NP] @ V[y][:NP])               # noqa: E731
            Rr = lambda x, y, V=V: -float((V[x][NP:] * self.d[NP:]) @ V[y][NP:])   # noqa: E731
            sg *= (-1) ** round(L(0, 2) - Rr(0, 2) + L(1, 2) - Rr(1, 2))
            val, p = sphere(L(0, 1), L(0, 2), Rr(0, 1), Rr(0, 2))
            pole |= p
            tot += complex(self.C[a, r]) * sg * val
        return tot, pole


def sphere(a, b, ab, bb):
    """int d^2z z^a (1-z)^b conj(z)^ab conj(1-z)^bb, and True at a pole (massless exchange)."""
    a, b, ab, bb = (mp.mpf(round(x * 36)) / 36 for x in (a, b, ab, bb))
    assert abs((a - ab) - mp.nint(a - ab)) < 1e-9 and abs((b - bb) - mp.nint(b - bb)) < 1e-9
    try:
        v = mp.pi * mp.gammaprod([1 + a, 1 + b, -1 - ab - bb], [-ab, -bb, a + b + 2])
    except (ValueError, ZeroDivisionError):
        return mp.nan, True
    if mp.isinf(v):
        return 0.0, True
    return float(v), False
