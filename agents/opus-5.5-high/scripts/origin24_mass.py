# ruff: noqa: E501, E741
r"""One-loop masses of the charged scalars of any string of origin24_string (turned or not), from the two-point function on the torus  (task origin-24).

Same formula as origin23_torus, for products in (1/den) Z and N w in the invariant lattice:
    m^2 = -(1/2) int d^2 tau / y^4 (y/pi^2) int d^2 z  <mean over k> sum_p (+-) q^(p_L^2/2) conj(q)^(p_R^2/2) e(z w.p_L - conj(z) k.p_R) |theta_1'/theta_1(z)|^4 / (eta^24 conj(eta)^12)    (D = 6),
k = k0 + f, f in the supercurrent, f.k0 = -1.
Left side: sum of 1, m, m^2 - p^2/10 (m = w.p_L) over every coset = vector-valued modular forms of weight 10, 11, 12, fixed by the vectors of norm <= 2 (least squares on the covariance under tau -> -1/tau).
The cosets i + j w share their parts orthogonal to w: 3 N equations for 2 N unknowns.
"""
import itertools
import tempfile
from pathlib import Path

import numpy as np
import origin23_torus as T23
from numpy.polynomial.legendre import leggauss
from origin23_torus import MASS, bump, eta, nodes, th1
from origin24_modular import R4, SD4, near

PI = np.pi
TOL = 1e-6
LEV = {"1/2,1/2 D4": (2, 2), "1/3,1/3 A2^2": (3, 3)}                    # (den, N)
JM = 7                                                                 # powers of q kept


def supercurrent(name):
    """Vectors (u; r) of norm 3 of the supercurrent, equal weights, in the frame where the turn is a shift."""
    out, e = [], np.eye(8)
    if name == "1/2,1/2 D4":
        for (i, j), k in zip(((0, 2), (1, 3)), (6, 7), strict=True):
            out += [x * e[i] + y * e[j] + z * e[k] for x, y, z in itertools.product((1, -1), repeat=3)]
        return np.array(out)
    if name == "1/3,1/3 A2^2":
        e = np.eye(10)
        for p in (0, 1):
            for a, b in ((0, 1), (1, 2), (2, 0)):                      # roots with product 1/3 mod 1 with u0
                f = e[3 * p + a] - e[3 * p + b] - e[8 + p]
                out += [f, -f]
        return np.array(out)
    raise ValueError(name)


class Tables:
    """Integral over the torus for all classes mu, nu = i/den mod 2N."""

    def __init__(self, den, N, path=None):
        self.den, self.N, self.Q = den, N, 2 * N * den
        self.MU = np.arange(self.Q)[:, None] / den + 2 * N * np.arange(-5, 6)[None]
        self.n = nodes()
        self.t = np.array([x[0] for x in self.n])
        self.w, self.i = np.array([x[1] for x in self.n]), np.array([x[2] for x in self.n])
        path = path or f"{tempfile.gettempdir()}/origin24_tab_{den}_{N}.npz"      # made in about 5 minutes if missing
        if Path(path).exists():
            self.J = np.load(path)["J"]
        else:
            self.J = np.array([self.table(t) for t in self.t])
            np.savez(path, J=self.J)
        self.et = np.array([eta(x)**24 * np.conj(eta(x))**12 for x in self.t])

    def vt(self, z, t):
        return np.array([np.tensordot(np.exp(.5j * PI * t * m * m), np.exp(2j * PI * np.multiply.outer(m, z)), (0, 0)) for m in self.MU])

    def table(self, t, N=128, rho=.495):
        y, Q = t.imag, self.Q
        M = int(np.ceil(N * max(1, y) / 8)) * 8
        s, r = np.meshgrid(np.arange(N) / N, np.arange(M) / M - .5, indexing="ij")
        z = s + r * t
        zz = np.min([np.abs(z - a - b * t) for a in (-1, 0, 1, 2) for b in (0, -1, 1)], axis=0)
        w = 1 - bump(zz / rho)
        ok = w > 0
        z, w = z[ok], w[ok] * y / (N * M)
        dt1 = 2 * PI * np.exp(1j * PI * t / 12)**3 * np.prod(1 - np.exp(2j * PI * t * np.arange(1, 40)))**3
        f = np.abs(dt1 / th1(z, t))**4 * w
        V = self.vt(z, t)
        J = (V * f) @ V.conj().T
        x, g = leggauss(48)
        a = np.exp(2j * PI * (np.arange(40) + .5) / 40)
        r0 = .06
        rr = np.r_[r0 + (rho - r0) * (x + 1) / 2, r0, 1.5 * r0]
        Z = np.multiply.outer(rr, a)
        V = self.vt(Z.ravel(), t).reshape(Q, 50, 40)
        F = np.abs(dt1 * Z / th1(Z.ravel(), t).reshape(50, 40))**4
        G = np.einsum("iab,jab,ab->ija", V, V.conj(), F, optimize=True) / 40
        v0 = np.array([np.exp(.5j * PI * t * m * m) @ np.c_[np.ones(len(m)), 2j * PI * m] for m in self.MU])
        A, B = np.outer(v0[:, 0], v0[:, 0].conj()), np.outer(v0[:, 1], v0[:, 1].conj())
        rad = (bump(rr / rho) * G - A[..., None] - B[..., None] * rr**2) / rr**3 * 2 * PI
        p, q = rad[..., 48] / r0, rad[..., 49] / (1.5 * r0)
        c2 = (q - p) / (1.25 * r0**2)
        rad = np.concatenate([rad[..., :48] * g * (rho - r0) / 2, ((p - c2 * r0**2) * r0**2 / 2 + c2 * r0**4 / 4)[..., None]], -1)
        J = J + rad.sum(-1) - PI * A / rho**2 + 2 * PI * B * np.log(rho)
        k = 2 * self.den                                               # z -> z + tau
        J = sum(np.roll(J, (k * j, k * j), (0, 1)) for j in range(self.N)) / self.N
        return np.where(np.subtract.outer(np.arange(Q), np.arange(Q)) % self.den == 0, J, 0)

    def total(self, f):
        """(integral of f/y^4, coefficient of the massless tail, misfit, coefficient of y^2: cubic coupling at tree level).  As origin23_torus, with the decays exp(-4 pi E y) of the first massive levels E of this class."""
        v = f @ (self.w / self.t.imag)
        top = T23.TOPY
        ys = np.linspace(2.1, top, 10)
        line = np.array([f[self.i == k].mean() for k in range(10)])
        ds = [(1, 0), (1, 1), (2, 0), (2, 1), (3, 0), (3, 1)] if self.den == 2 else [(2 / 3, 0), (2 / 3, 1), (4 / 3, 0), (4 / 3, 1), (2, 0), (2, 1)]
        fun = [lambda y: y, lambda y: y * y] + [lambda y, k=k, p=p: y**(1 + p) * np.exp(-PI * k * (y - 2.1)) for k, p in ds]
        A = np.array([z(ys) for z in fun]).T
        c = np.linalg.lstsq(A / ys[:, None], line / ys, rcond=None)[0]
        x, g = leggauss(60)
        z = top + 4 * (x + 1)
        tail = c[0] / (2 * top**2) + c[1] / top + sum(4 * (g * h(z) / z**4).sum() * q for h, q in zip(fun[2:], c[2:], strict=True))
        return v + tail, c[0], np.abs(A @ c - line).max(), c[1]


class Weil:
    """Forms of weight 10 + d on the cosets of a Class from their coefficients of norm <= 2."""

    def __init__(self, C, dot, q):
        """dot, q: products mod 1 and norms mod 2 of the left cosets."""
        self.N, self.dot, self.q = C.N, dot, q
        self.E = np.exp(-2j * PI * dot) / np.sqrt(C.N)
        self.e = np.where(q > 2 - 1e-6, 0, q) / 2                      # lowest power
        self.op = {}

    def operator(self, d):
        """Least squares for the coefficients of power > 1 given those of power <= 1."""
        ex = (self.e[:, None] + np.arange(JM)).ravel()
        B = np.repeat(np.arange(self.N), JM)
        z = np.array([.06 + 1.0j, .27 + 1.02j, -.41 + .98j, .15 + 1.08j])
        rows, hi = [], ex > 1 + 1e-6
        sc = np.exp(-2 * PI * ex * .92) * (1 + ex)**(9 + d)
        fac = 1j**d
        for t in z:
            M = np.zeros((self.N, len(ex)), complex)
            M[B, np.arange(len(ex))] += np.exp(-2j * PI / t * ex)
            M -= fac * (-1j * t)**(10 + d) * self.E[:, B] * np.exp(2j * PI * t * ex)[None]
            rows.append(M)
        M = np.concatenate(rows)
        M = np.r_[M.real, M.imag]
        H = M[:, hi] / sc[hi]
        G = H.T @ H                                                    # normal equations are enough: checked by the misfit
        G[np.diag_indices(len(G))] += 1e-15 * np.trace(G) / len(G)
        self.op[d] = np.linalg.cholesky(G), H, M[:, ~hi], sc[hi], hi, ex.reshape(self.N, JM)

    def solve(self, low, d):
        """low: cosets x powers x columns, only the entries of power <= 1 are used; returns all the coefficients and the relative misfit."""
        from scipy.linalg import cho_solve
        if d not in self.op:
            self.operator(d)
        L, H, K, sc, hi, ex = self.op[d]
        x = low.reshape(self.N * JM, -1).copy()
        x[hi] = 0
        b = -K @ x[~hi]
        y = cho_solve((L, True), H.T @ b)
        y += cho_solve((L, True), H.T @ (b - H @ y))
        x[hi] = y / sc[:, None]
        return x.reshape(low.shape), np.abs(H @ y - b).max() / max(np.abs(b).max(), 1e-30)


class Masses:
    def __init__(self, S, tab):
        self.S, self.C, self.tab = S, S.C, tab
        C = self.C
        self.F = supercurrent(C.name)
        vec, lab = [], []
        for a in itertools.product(*(range(o) for o in C.ord)):
            for _, w, i in S.vectors(a, 2.):
                assert i >= 0
                vec.append(w)
                lab.append(i)
        self.vec, self.lab = np.array(vec), np.array(lab)
        d = self.vec @ self.vec.T - C.dot[np.ix_(self.lab, self.lab)]
        assert np.abs(d - np.round(d)).max() < 1e-4, "products of the cosets"
        n = (self.vec**2).sum(1) - C.q[self.lab]
        assert np.abs(n / 2 - np.round(n / 2)).max() < 1e-4, "norms"
        if not hasattr(C, "weil"):
            C.weil = Weil(C, C.dot, C.q)
            C.memo = {}
        self.W = C.weil
        self.pw = np.round((self.vec**2).sum(1) / 2 - self.W.e[self.lab]).astype(int)
        self.F0, self.err0 = self.forms([np.ones(len(vec))], 0)
        z = np.exp(2j * PI * self.W.op[0][5][:, :, None] * tab.t)       # q powers, cosets x power x node
        self.z = z
        self.f0 = np.einsum("ij,ijt->it", self.F0[..., 0], z)
        self.f0n = np.einsum("ij,ijt->it", self.F0[..., 0] * 2 * self.W.op[0][5], z)   # sum of p^2 q^(p^2/2)

    def forms(self, vals, d):
        low = np.zeros((self.C.N, JM, len(vals)))
        for k, v in enumerate(vals):
            np.add.at(low[..., k], (self.lab, self.pw), v)
        return self.W.solve(low, d)

    def scalars(self):
        """[(w, coset, [k0])] of the massless charged scalars; the antiparticle -w is left out."""
        C, out, seen = self.C, [], set()
        for a in itertools.product(*(range(o) for o in C.ord)):
            s = [sum(x * y[i] for x, y in zip(a, C.sh, strict=True)) for i in (0, 1)]
            for ic, c in enumerate(C.cl):
                for r in near(SD4, R4[1] + s[1], 1.):
                    if np.abs(r[:C.sp]).max() > .5:
                        continue
                    for u in near(C.S, c + s[0], 1 - r @ r + 1e-9):
                        if abs(u @ u + r @ r - 1) > 1e-5:
                            continue
                        i = C.ix[C.key(ic, a, np.array([u @ x[0] + r @ x[1] for x in C.sh]) + 0.)]
                        out.append((i, np.r_[u, r]))
        res = {}
        for j in np.flatnonzero(np.abs((self.vec**2).sum(1) - 2) < 1e-5):
            k0 = [k for i, k in out if i == self.lab[j]]
            key = tuple(np.round(self.vec[j], 4) + 0.)
            if k0 and tuple(np.round(-self.vec[j], 4) + 0.) not in seen:
                seen.add(key)
                res[j] = k0
        return res

    def pieces(self, k0):
        return self.F[np.abs(self.F @ k0 + 1) < TOL] + k0

    def right(self, k, top=6.5):
        """R[coset, nu, level]: sum of (+-) over the right vectors, one for each part orthogonal to k; levels in 1/72."""
        C, T = self.C, self.tab
        key = tuple(np.round(k, 5))
        if key in C.memo:
            return C.memo[key]
        nu, rows = C.S.shape[1], []
        for a in itertools.product(*(range(o) for o in C.ord)):
            s = [sum(x * y[i] for x, y in zip(a, C.sh, strict=True)) for i in (0, 1)]
            for l, sg in ((1, 1), (2, -1)):
                rr = near(SD4, R4[l] + s[1], top + T.N**2 / 2)
                for ic, c in enumerate(C.cl):
                    uu = near(C.S, c + s[0], top + T.N**2 / 2)
                    n = np.add.outer(uu @ k[:nu], rr @ k[nu:])
                    nn = np.add.outer((uu * uu).sum(1), (rr * rr).sum(1)) - n * n / 2
                    p, q = np.nonzero((n > -T.N + TOL) & (n < T.N + TOL) & (nn < top))
                    b = np.array([uu[p] @ x[0] + rr[q] @ x[1] for x in C.sh]).T
                    bi = np.round(720 * (b % 1)).astype(int) % 720
                    code = bi @ 720**np.arange(bi.shape[1])
                    for z in np.unique(code):
                        o = code == z
                        i = C.ix[C.key(ic, a, b[o][0])]
                        m = n[p[o], q[o]] * T.den
                        assert np.abs(m - np.round(m)).max() < 1e-5
                        rows.append(np.c_[np.full(o.sum(), i), np.round(m).astype(int) % T.Q, np.round(72 * nn[p[o], q[o]]).astype(int), np.full(o.sum(), sg)])
        R = np.concatenate(rows)
        x, ix = np.unique(R[:, :3], axis=0, return_inverse=True)
        v = np.bincount(ix.ravel(), R[:, 3])
        x, v = x[v != 0], v[v != 0]
        out = np.zeros((C.N, T.Q, len(T.t)), complex)                  # sum of (+-) conj(q)^(level/2)
        lev, il = np.unique(x[:, 2], return_inverse=True)
        big = np.zeros((C.N * T.Q, len(lev)))
        big[x[:, 0] * T.Q + x[:, 1], il] = v
        out = (big @ np.exp(-1j * PI * np.outer(lev / 72, T.t.conj()))).reshape(out.shape)
        C.memo[key] = out
        return out

    def left(self, j):
        """h[coset, mu, node] . J for the scalar j."""
        C, T, w = self.C, self.tab, self.vec[j]
        m = self.vec @ w
        n2 = (self.vec**2).sum(1)
        D, e1 = self.forms([m], 1)
        H, e2 = self.forms([m * m - n2 / 10], 2)
        d1 = np.einsum("ij,ijt->it", D[..., 0], self.z)
        h2 = np.einsum("ij,ijt->it", H[..., 0], self.z) + self.f0n / 10
        i0 = self.lab[j]
        sh = shift(C, i0)
        m0 = np.round(T.den * (C.dot[:, i0] % 1)).astype(int) % T.den
        N, Q, den = T.N, T.Q, T.den
        TT = np.array([np.exp(.5j * PI * T.t[:, None, None] * T.MU[None]**2) * T.MU[None]**q for q in range(3)]).sum(-1)   # power, node, mu
        ch = [np.arange(C.N)]
        for _ in range(N - 1):
            ch.append(sh[ch[-1]])
        ch = np.array(ch)                                              # i + j w
        out = np.zeros((C.N, Q, len(T.t)), complex)
        mis = 0.
        Y = np.array([[M[ch[s]] for M in (self.f0, d1, h2)] for s in range(N)])        # chain, moment, coset, node
        for a in range(den):
            i = np.flatnonzero(m0 == a)
            if not len(i):
                continue
            # unknown (x, l) = part of coset i + x w with mu = a/den + l, l = 0, 1:   h[i + s w, a/den + l + 2 (s - x)]
            A = np.zeros((len(T.t), 3 * N, 2 * N), complex)
            for s, x, l, q in itertools.product(range(N), range(N), range(2), range(3)):
                A[:, 3 * s + q, 2 * x + l] = TT[q][:, (a + den * (l + 2 * (s - x))) % Q]
            nr = np.abs(A).max(2, keepdims=True)
            y = Y[:, :, i].reshape(3 * N, len(i), -1).transpose(2, 0, 1) / nr
            X = np.linalg.pinv(A / nr) @ y
            mis = max(mis, np.abs((A / nr) @ X - y).max() / np.abs(y).max())
            for x, l in itertools.product(range(N), range(2)):
                out[i, (a + den * (l - 2 * x)) % Q] = X[:, 2 * x + l].T
        self.errors = e1, e2, mis
        return np.einsum("imt,tmn->int", out, T.J, optimize=True)

    def mass(self, j, k0, raw=False):
        """(m^2, massless tail, misfit of the tail, tree-level cubic) for the scalar (vec[j]; k0)."""
        if getattr(self, "last", None) != j:
            self.h, self.last = self.left(j), j
        ks = self.pieces(k0)
        assert len(ks)
        f = sum((self.h * self.right(k)).sum((0, 1)) for k in ks) / len(ks) * self.tab.t.imag / PI**2 / self.tab.et
        if raw:
            return f
        r = self.tab.total(f.real)
        return -.5 * r[0] * MASS, r[1], r[2], r[3]


def shift(C, i0):
    """Index of the coset i + i0 for every i, from the characters."""
    if ("sh", i0) not in C.memo:
        ch = lambda X: np.round(360 * (X % 1)).astype(int) % 360       # noqa: E731
        look = {row.tobytes(): i for i, row in enumerate(ch(C.dot))}
        C.memo["sh", i0] = np.array([look[row.tobytes()] for row in ch(C.dot + C.dot[i0])])
    return C.memo["sh", i0]
