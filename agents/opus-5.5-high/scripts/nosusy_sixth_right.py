# ruff: noqa: E501, E741
r"""Right side at the E6 point with the turn written as a shift: exact supercurrent and exact cubic couplings  (task nosusy-sixth, steps 1 and 2).

Vectors K = (k in E6* + a x; r in V or S + a s), all bosonised.  The free coordinates dX_i are not the Cartan currents of this frame: they span another torus of E6 on which Ad(e(x)) acts by the turn.
It is found here by Vinberg's theorem: a generic element of the graded piece of degree -1, moved along the orbit of the invariant group to [y, y*] = 0, is regular; its centraliser is the torus.
G = sum_i psi_i dX_i + h.c. = sum c_f e(f.X), f = (root; -+e_i), f^2 = 3.  A massless scalar is e(K0.X), K0^2 = 1; the other picture is sum over f.K0 = -1 of c_f eps(f, K0) e((K0 + f).X).
Three scalars couple at tree level when K1 + K2 + K3 = -f with c_f != 0 (the left factor is a structure constant when the three left weights sum to zero).
Run: python FILE       (controls and the two turns)
"""
import itertools
from collections import Counter

import numpy as np
from turn_theorem_spectrum import LX, TOL

L = LX["E6"]


class Algebra:
    """Simple algebra of rank 6 in the basis (6 Cartan, roots): matrices of ad and the adjoint operation from vertex operators.  Default E6; the control uses D6."""

    def __init__(self, L=L):
        self.L, R = L, L.R
        self.bil = np.triu(np.round(L.S @ L.S.T).astype(int), 1) + np.eye(6, dtype=int)
        self.m, self.d = len(R), R.shape[1]
        self.n = self.m + 6
        eps = self.eps
        q = np.linalg.svd(L.S)[2][:6]                                      # orthonormal basis of the span
        self.q, self.H = q, R @ q.T
        at = {tuple(np.round(r, 3) + 0.): i for i, r in enumerate(R)}
        self.at = at
        N = np.round(np.real([[eps(a, b) for b in R] for a in R])).astype(int)
        self.N = N
        self.sum = np.full((self.m, self.m), -1)
        IP = np.round(R @ R.T).astype(int)
        for i, j in np.argwhere(IP == -1):
            self.sum[i, j] = at[tuple(np.round(R[i] + R[j], 3) + 0.)]
        self.neg = np.array([at[tuple(np.round(-r, 3) + 0.)] for r in R])
        self.IP = IP

    def eps(self, a, b):
        """Cocycle, bilinear exponent; b may be fractional."""
        return np.exp(1j * np.pi * ((np.asarray(a) @ self.L.W.T) @ self.bil @ (np.asarray(b) @ self.L.W.T)))

    def ad(self, h, y):
        """Matrix of ad(h.H + sum y_a E_a) on (Cartan, roots)."""
        M = np.zeros((self.n, self.n), complex)
        M[6:, :6] -= y[:, None] * self.H                                   # [E_a, H_i] = -a_i E_a
        M[np.arange(6, self.n), np.arange(6, self.n)] += self.H @ h
        i, j = np.nonzero(self.sum >= 0)
        np.add.at(M, (6 + self.sum[i, j], 6 + j), self.N[i, j] * y[i])
        j = np.arange(self.m)                                                 # [E_a, E_-a] = eps(a, -a) a.H
        i = self.neg[j]
        M[:6, 6 + j] += (self.N[i, j] * y[i])[None] * self.H[i].T
        return M

    def star(self, y):
        """y* for a root part: E_a* = eps(a, -a) E_-a."""
        out = np.zeros(self.m, complex)
        out[self.neg] = np.conj(y) * self.N[np.arange(self.m), self.neg]
        return out


ALG = Algebra()


class Current:
    """Torus and supercurrent for the shift x and angles s (three right fermions), g invariant."""

    def __init__(self, x, s, order, seed=0, alg=ALG):
        L, ALG, m_ = alg.L, alg, alg.m
        self.alg, self.d8 = alg, alg.d
        self.x, self.s = x, np.array(s, float)
        self.grade = np.round(order * (L.R @ x)).astype(int) % order
        m = [int(round(-order * t)) % order for t in s]                    # degree of the partner of psi_i
        rng = np.random.default_rng(seed)
        g0 = self.grade == m[0]
        y = np.where(g0, rng.normal(size=m_) + 1j * rng.normal(size=m_), 0)
        for _ in range(20000):
            y = y / np.linalg.norm(y)
            c = ALG.ad(np.zeros(6), y) @ np.r_[np.zeros(6), ALG.star(y)]   # [y, y*]
            if np.linalg.norm(c) < 1e-13:
                break
            y = y - .2 * (ALG.ad(c[:6], c[6:]) @ np.r_[np.zeros(6), y])[6:]
        self.moment = np.linalg.norm(c)
        assert self.moment < 1e-10, self.moment
        u, d, v = np.linalg.svd(ALG.ad(np.zeros(6), y))
        Z = v[-6:].conj()
        self.gap = d[-7], d[-6]
        assert d[-6] < 1e-8 < 1e-3 < d[-7], d[-8:]
        gr = np.r_[np.zeros(6, int), self.grade]
        self.c = np.zeros((3, alg.n), complex)
        for t in sorted(set(m)):
            P = Z * (gr == t)[None]
            w, e, V = np.linalg.svd(P)
            i = [k for k in range(3) if m[k] == t]
            assert (e > .5).sum() == len(i), (t, e)
            self.c[i] = V[:len(i)]
        assert np.abs(self.c[:, :6]).max() < 1e-9 and np.abs(self.c @ self.c.conj().T - np.eye(3)).max() < 1e-9
        for i, j in itertools.product(range(3), repeat=2):
            for z in (self.c[j, 6:], ALG.star(self.c[j, 6:])):
                assert np.abs(ALG.ad(np.zeros(6), self.c[i, 6:]) @ np.r_[np.zeros(6), z]).max() < 1e-7, "not abelian"
        f, a = [], []
        for i in range(3):
            e = np.zeros(4)
            e[1 + i] = 1
            for z, sg in ((self.c[i, 6:], 1), (ALG.star(self.c[i, 6:]), -1)):
                for k in np.flatnonzero(np.abs(z) > 1e-9):
                    f.append(np.r_[L.R[k], sg * e])
                    a.append(z[k])
        self.f, self.a = np.array(f), np.array(a)

    def raise_(self, K):
        """[(K + f, amplitude)] of the other picture of a massless scalar K = (k (8), r (4))."""
        d = self.f @ K
        assert d.min() > -1 - TOL, d.min()
        i = np.flatnonzero(np.abs(d + 1) < TOL)
        out, d8 = [], self.d8
        for j in i:
            f = self.f[j]
            t = np.pi * sum(f[d8 + p] * K[d8 + q] for p in range(1, 4) for q in range(1, p))
            out.append((K + f, self.a[j] * self.alg.eps(f[:d8], K[:d8]) * np.exp(1j * t)))
        return out

    def cubic(self, K1, K2, K3):
        """|amplitude|: 0 if no f of the supercurrent closes the sum."""
        z = -(K1 + K2 + K3)
        i = np.flatnonzero(np.abs(self.f - z).max(1) < 1e-5)
        return float(np.abs(self.a[i]).max()) if len(i) else 0.


def grading(order, dims):
    """Shifts x of E6 (Kac) whose grading of the 78 currents has the given dimensions."""
    from turn_theorem_spectrum import kac
    out = []
    for lift in (kac(L, order),):
        for x in lift:
            n = np.bincount(np.round(order * (L.R @ x)).astype(int) % order, minlength=order)
            n[0] += 6
            if tuple(n) == tuple(dims):
                out.append(x)
    return out


def scalars(x, s, order, bad=(), low=False, L=L):
    """Right states of massless scalars by sector, before the projection: K0^2 = 1, r0 = 0, local with the supercurrent.  s = (s0; s1, s2, s3).  low: also the tachyonic ones."""
    from turn_theorem_spectrum import reduce4, right_fermions
    out = []
    for a in range(order):
        for b in bad or (0,):
            for r in right_fermions(reduce4(a * np.array(s) + b * np.array([1., 0, 0, 0])), True):
                if abs(r[0]) > .4:
                    continue
                for w in L.classes:
                    for k in L.near(w + a * x, 1.):
                        n = k @ k + r @ r
                        if abs(n - 1) < 1e-6 or low and n < 1:
                            out.append((a, b, np.r_[k, r], n / 2 - .5))
    return out


def cubics(cur, sc):
    """Counter of the allowed triples by sector; only triples with a1 + a2 + a3 = 0 mod order, b likewise."""
    K = np.array([z[2] for z in sc])
    out = Counter()
    for i in range(len(K)):
        for f in cur.f[np.abs(cur.f @ K[i] + 1) < 1e-6]:
            y = -(K[i] + f) - K
            for j in np.flatnonzero(np.abs((y * y).sum(1) - 1) < 1e-5):
                for m in np.flatnonzero(np.abs(K - y[j]).max(1) < 1e-5):
                    if i <= j <= m:
                        out[tuple(sorted(sc[q][:2] for q in (i, j, m)))] += 1
    return out


if __name__ == "__main__":
    from turn_theorem_quarter import Point
    D6 = Point(("D", 6))
    x4 = next(x for x in D6.kac(4, np.zeros(6)) if tuple(np.bincount(np.round(4 * (D6.R @ x)).astype(int) % 4, minlength=4) + [6, 0, 0, 0]) == (16, 16, 18, 16))
    A = Algebra(D6)
    for lab, bad in (("supersymmetric", ()), ("with a separate h = (-1)^F: cubics must appear (nosusy-quarter)", (0, 1))):
        cur = Current(x4, (.25, .25, -.5), 4, alg=A)
        sc = scalars(x4, (0, .25, .25, -.5), 4, bad, L=D6)
        print("control D6, turn (1/4,1/4,-1/2)", lab, "| massless", dict(Counter(z[:2] for z in sc)), "cubics", dict(cubics(cur, sc)))
    X6 = L.rho / 6
    x3 = [x for x in grading(3, (24, 27, 27))]
    print("order 3 shifts", len(x3))
    for name, x, s, n, bad in (("control: supersymmetric turn (1/3,1/3,-2/3)", x3[0], (0, 1 / 3, 1 / 3, -2 / 3), 3, ()), ("control: supersymmetric turn (1/6,1/6,-1/3)", X6, (0, 1 / 6, 1 / 6, -1 / 3), 6, ()),
                               ("one generator: the same x (-1)^F", X6, (1, 1 / 6, 1 / 6, -1 / 3), 6, ()), ("(5/6,5/6,-2/3) of nosusy-class", X6, (0, 5 / 6, 5 / 6, -2 / 3), 6, ()), ("separate h: (1/6,1/6,-1/3) and (-1)^F", X6, (0, 1 / 6, 1 / 6, -1 / 3), 6, (0, 1)),
                               ("order 3 and separate h", x3[0], (0, 1 / 3, 1 / 3, -2 / 3), 3, (0, 1))):
        try:
            cur = Current(x, s[1:], n)
        except AssertionError as e:
            print(name, "no torus", e)
            continue
        sc = scalars(x, s, n, bad, low=True)
        low = Counter((a, b, round(e, 4)) for a, b, _, e in sc if e < -1e-6)
        sc = [z for z in sc if abs(z[3]) < 1e-6]
        norm = [sum(abs(c)**2 for _, c in cur.raise_(z[2])) for z in sc]
        print(name, "| moment", f"{cur.moment:.0e}", "terms of G", len(cur.f), "| norms of the other picture", round(min(norm), 6), round(max(norm), 6))
        print("   right energies below zero", dict(low), "| massless", dict(Counter(z[:2] for z in sc)))
        print("   cubics allowed", dict(cubics(cur, sc)), flush=True)
