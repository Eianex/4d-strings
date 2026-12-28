# ruff: noqa: E501, E741
r"""One-loop masses of the scalars of the quarter-turn strings from the two-point function on the torus  (task nosusy-quarter).

Generalises origin23_torus.py (task origin-23, half turn, products w.p in halves, 2 w in the invariant lattice) to products in quarters and 4 w in the invariant lattice.
    m^2 = -(1/2) int d^2 tau / y^3 (y/pi^2) int d^2 z  sum_k |c_k|^2 sum_p (+-) q^(p_L^2/2) conj(q)^(p_R^2/2) e(z w.p_L - conj(z) k.p_R) |theta_1'(0)/theta_1(z)|^4 / (eta^24 conj(eta)^12),
k = k0 + f, f in the supercurrent (F below), f.k0 = -1.   m = w.p_L is known modulo 8 in every coset; the four cosets delta + j w share the orthogonal parts, so 12 equations (1, m, m^2 of four cosets) fix 8 unknowns.
Right vectors: one for each orthogonal part modulo (w; k), n = k.p_R in (-1, 1], counted 4 times.   Masses in units g^2 M_s^2/(96 pi^2), as in origin22_mass (MASS).
Conditions: norms of the left vectors in halves (points D6 and D4 + A1^2).
"""
import itertools
from math import comb, prod

import numpy as np
from numpy.polynomial.legendre import leggauss
from origin22_half import dvec

PI = np.pi
MASS = 3 / (2 * PI**2)
TOL = 1e-6
Q = 32                                                                 # classes m = i/4 mod 8


def supercurrent():
    """The 24 vectors (y; r), norm 3, equal weights 1/4:  see nosusy_quarter.py for the Cartan.  psi_1, psi_2 with (axes 2, 4 and 5, 6), psi_3 with axes 1, 3."""
    e = np.eye(10)
    out = []
    for p, b in ((7, 4), (8, 5)):                                      # r_1, y_5 and r_2, y_6
        for a, s in ((1, -1), (3, 1)):                                 # invariant axis 2 with psi conj(b), axis 4 (phase -1) with psi b
            out += [x * e[a] + z * (e[p] + s * e[b]) for x in (1, -1) for z in (1, -1)]
    out += [x * e[0] + y * e[2] + z * e[9] for x in (1, -1) for y in (1, -1) for z in (1, -1)]
    return np.array(out)


FS = supercurrent()


def pieces(k0):
    """Vectors k = k0 + f, norm 2, equal weights."""
    return FS[np.abs(FS @ k0 + 1) < TOL] + k0


def th1(z, t, n=9):
    k = np.arange(-n, n + 1) + .5
    return -1j * np.tensordot((-1.)**(k - .5) * np.exp(1j * PI * t * k * k), np.exp(2j * PI * np.multiply.outer(k, z)), (0, 0))


MU = np.arange(Q)[:, None] / 4 + 8 * np.arange(-3, 3)[None]            # m of each class


def vt(z, t):
    return np.array([np.tensordot(np.exp(.5j * PI * t * m * m), np.exp(2j * PI * np.multiply.outer(m, z)), (0, 0)) for m in MU])


def bump(x):
    x = np.clip((x - .15) / .85, 1e-12, 1 - 1e-12)
    a, b = np.exp(-1 / x), np.exp(-1 / (1 - x))
    return b / (a + b)


def table(t, N=128, rho=.495):
    """J[mu, nu], regular part of the integral over the torus (as origin23_torus.table)."""
    y = t.imag
    M = int(np.ceil(N * max(1, y) / 8)) * 8
    s, r = np.meshgrid(np.arange(N) / N, (np.arange(M) + .0) / M - .5, indexing="ij")
    z = s + r * t
    zz = np.min([np.abs(z - a - b * t) for a in (-1, 0, 1, 2) for b in (0, -1, 1)], axis=0)
    w = 1 - bump(zz / rho)
    ok = w > 0
    z, w = z[ok], w[ok] * y / (N * M)
    dt1 = 2 * PI * np.exp(1j * PI * t / 12)**3 * np.prod(1 - np.exp(2j * PI * t * np.arange(1, 40)))**3
    f = np.abs(dt1 / th1(z, t))**4 * w
    V = vt(z, t)
    J = (V * f) @ V.conj().T
    x, g = leggauss(48)
    a = np.exp(2j * PI * (np.arange(40) + .5) / 40)
    r0 = .06
    rr = np.r_[r0 + (rho - r0) * (x + 1) / 2, r0, 1.5 * r0]
    Z = np.multiply.outer(rr, a)
    V = vt(Z.ravel(), t).reshape(Q, 50, 40)
    F = np.abs(dt1 * Z / th1(Z.ravel(), t).reshape(50, 40))**4
    G = np.einsum("iab,jab,ab->ija", V, V.conj(), F, optimize=True) / 40
    v0 = np.array([np.exp(.5j * PI * t * m * m) @ np.c_[np.ones(len(m)), 2j * PI * m] for m in MU])
    A, B = np.outer(v0[:, 0], v0[:, 0].conj()), np.outer(v0[:, 1], v0[:, 1].conj())
    c = bump(rr / rho)
    rad = (c * G - A[..., None] - B[..., None] * rr**2) / rr**3 * 2 * PI
    p, q = rad[..., 48] / r0, rad[..., 49] / (1.5 * r0)
    c2 = (q - p) / (1.25 * r0**2)
    rad = np.concatenate([rad[..., :48] * g * (rho - r0) / 2, ((p - c2 * r0**2) * r0**2 / 2 + c2 * r0**4 / 4)[..., None]], -1)
    J = J + rad.sum(-1) - PI * A / rho**2 + 2 * PI * B * np.log(rho)
    J = sum(np.roll(J, (8 * j, 8 * j), (0, 1)) for j in range(4)) / 4
    return np.where(np.subtract.outer(np.arange(Q), np.arange(Q)) % 4 == 0, J, 0)


def xy(t, n=9):
    m = np.arange(-n, n + 1)
    a, b = np.exp(2j * PI * t * m * m), np.exp(2j * PI * t * (m + .5)**2)
    return np.array([a.sum(), b.sum()]), np.array([(a * 2 * m * m).sum(), (b * 2 * (m + .5)**2).sum()])


def series(N, top):
    x, y = np.zeros(top + 1), np.zeros(top + 1)
    for m in range(-6, 7):
        if 4 * m * m <= top:
            x[4 * m * m] += 1
        if (2 * m + 1)**2 <= top:
            y[(2 * m + 1)**2] += 1
    out = np.zeros((N + 1, top + 1))
    px, py = [np.eye(top + 1)[0]], [np.eye(top + 1)[0]]
    for _ in range(N):
        px.append(np.convolve(px[-1], x)[:top + 1])
        py.append(np.convolve(py[-1], y)[:top + 1])
    for j in range(N + 1):
        out[j] = np.convolve(px[N - j], py[j])[:top + 1]
    return out


def smatrix(N):
    out = np.zeros((N + 1, N + 1))
    P = np.polynomial.polynomial
    for j in range(N + 1):
        out[:, j] = P.polymul(P.polypow([1, 1], N - j), P.polypow([1, -1], j))[:N + 1] / 2**(N / 2)
    return out


class Torus:
    """Cosets of the invariant left lattice, their light vectors and their modular forms."""

    def __init__(self, M, top=3.):
        self.M, L = M, M.left
        self.S = np.array([x[0] for x in M.sh])
        self.lab, self.vec, self.rep = [], [], []
        gens = L.L
        gch = np.round(gens @ self.S.T * 8).astype(int) % 8
        nG, same, self.ix = prod(M.ord), {}, {}
        for c in range(4):
            for a in itertools.product(*(range(o) for o in M.ord)):
                x0 = L.rep[c] + np.array(a) @ self.S
                W = L.near(x0, top)
                assert not len(W) or np.abs(W @ self.S.T * 8 - np.round(W @ self.S.T * 8)).max() < 1e-4
                ch = np.round(W @ self.S.T * 8).astype(int) % 8 if len(W) else np.zeros((0, len(M.ord)), int)
                got, new = {tuple(np.round(self.S @ x0 * 8).astype(int) % 8): x0}, [x0]
                while new:
                    x = new.pop()
                    cx = np.round(self.S @ x * 8).astype(int)
                    for g, h in zip(gens, gch, strict=True):
                        k = tuple((cx + h) % 8)
                        if k not in got:
                            got[k] = x + g
                            new.append(x + g)
                assert nG % len(got) == 0, (len(got), nG)
                for k in sorted(got):
                    x = np.linalg.solve(L.G, L.L @ (got[k] - np.array([self.rep[j] for j in same[k]])).T).T if k in same else np.zeros((0, 1)) + .5
                    i = np.flatnonzero(np.abs(x - np.round(x)).max(1) < 1e-4) if len(x) else []
                    if len(i):
                        self.ix[c, a, k] = same[k][i[0]]
                        continue
                    same.setdefault(k, []).append(len(self.lab))
                    self.ix[c, a, k] = len(self.lab)
                    self.lab.append((c, a, k))
                    self.rep.append(got[k])
                    self.vec.append(W[(ch == np.array(k)).all(1)] if len(W) else W)
        self.rep = np.array(self.rep)
        self.D = len(self.lab)
        E = np.exp(2j * PI * (self.rep @ self.rep.T))
        self.E = E / np.sqrt(self.D)
        assert np.abs(self.E @ self.E.conj().T - np.eye(self.D)).max() < 1e-4, "the dual cosets"
        self.n4 = np.round((self.rep**2).sum(1) * 2).astype(int) % 4
        assert np.abs((self.rep**2).sum(1) * 2 - np.round((self.rep**2).sum(1) * 2)).max() < 1e-4, "norms in halves"
        self.norm = [np.round((v**2).sum(1) * 2).astype(int) if len(v) else np.zeros(0, int) for v in self.vec]
        self.top, self.nl, self.cache = int(2 * top), len(L.L), {}

    def forms(self, val, d, tol=1e-13):
        """As origin23_torus: polynomials in theta_3(2 tau), theta_2(2 tau) from the light vectors and the covariance; (coefficients, misfit of counts, misfit of covariance)."""
        N = self.nl + 2 * d
        b = np.sqrt([comb(N, j) for j in range(N + 1)])
        S = smatrix(N) / b[:, None] * b[None]
        ser = series(N, self.top) * b[:, None]
        sc = 1 / np.linalg.norm(ser, axis=0)
        ser = ser * sc
        free = (np.arange(N + 1)[None] - self.n4[:, None]) % 4 == 0
        kn = (np.arange(self.top + 1)[None] - self.n4[:, None]) % 4 == 0
        y = np.zeros((self.D, self.top + 1))
        for i, v in enumerate(val):
            if len(v):
                np.add.at(y[i], self.norm[i], v)
        y = np.where(kn, y * sc, 0)
        if np.abs(y).max() < 1e-7:
            return np.zeros((self.D, N + 1), complex), 0., 0.
        f = (-1j)**d

        def A(c):
            return np.where(kn, c @ ser, 0), c @ S.T - f * self.E @ c

        def At(p, q):
            return np.where(free, (p * kn) @ ser.T + q @ S - np.conj(f) * self.E.conj().T @ q, 0)
        c = np.zeros((self.D, N + 1), complex)
        r = At(y + 0j, np.zeros((self.D, N + 1), complex))
        p, rr = r, np.vdot(r, r).real
        r0 = rr
        for it in range(6000):
            u, v = A(p)
            al = rr / (np.vdot(u, u).real + np.vdot(v, v).real)
            c = c + al * p
            if it % 50 == 49:
                u, v = A(c)
                r = At(y - u, -v)
                new = np.vdot(r, r).real
                p, rr = r, new
                if new < tol**2 * r0:
                    break
                continue
            r = r - al * At(u, v)
            new = np.vdot(r, r).real
            p, rr = r + new / rr * p, new
            if new < (tol / 3)**2 * r0:
                break
        u, v = A(c)
        self.steps = it
        return c * b, np.abs((u - y) / sc).max(), np.abs(v).max() / np.abs(c).max()

    def left(self, w):
        one = [np.ones(len(v)) for v in self.vec]
        m = [v @ w if len(v) else np.zeros(0) for v in self.vec]
        P = [x * x / 2 - n / (2 * self.nl) for x, n in zip(m, self.norm, strict=True)]
        if not hasattr(self, "F0"):
            self.F0 = self.forms(one, 0)
        F, D, H = self.F0, self.forms(m, 1), self.forms(P, 2)
        sh = [self.find(self.rep + j * w) for j in range(4)]
        mu0 = np.round(4 * self.rep @ w).astype(int) % 4
        return F, D, H, sh, mu0

    def find(self, X):
        M = self.M
        k = np.round(X @ self.S.T * 8).astype(int) % 8
        out = np.full(len(X), -1)
        inv = np.linalg.solve(M.left.G, M.left.L)
        for c in range(4):
            for a in itertools.product(*(range(o) for o in M.ord)):
                z = (X - M.left.rep[c] - np.array(a) @ self.S) @ inv.T
                for i in np.flatnonzero(np.abs(z - np.round(z)).max(1) < 1e-4):
                    out[i] = self.ix[c, a, tuple(k[i])]
        assert (out >= 0).all(), "coset"
        return out

    def right(self, k, top=8.5, half=1.):
        """Histogram of the right vectors with n = k.p_R in (-half, half]: rows (coset of the left, n mod 8 in quarters, 8 (p_R^2 - n^2/2)), sign."""
        M, acc = self.M, {}
        g = M.g
        key0 = tuple(np.round(8 * k).astype(int)), half
        if key0 in self.cache:
            return self.cache[key0]
        for a in itertools.product(*(range(o) for o in M.ord)):
            aa = np.array(a)
            s = [sum(x * y[i] for x, y in zip(aa, M.sh, strict=True)) for i in (1, 2)]
            for c in range(4):
                U = dvec(M.n, c, s[0], top)
                for cl, sg in ((1, 1), (2, -1)):
                    R = dvec(4, cl, s[1], top)
                    if not len(R) or not len(U):
                        continue
                    nn = (U * U).sum(1)[:, None] + (R * R).sum(1)[None]
                    n = (U @ k[:M.n])[:, None] + (R @ k[M.n:])[None]
                    ok = (nn - n * n / 2 <= top - .5 + TOL) & (nn <= top + TOL) & (n > -half + TOL) & (n < half + TOL)
                    ch = [((U @ x[1])[:, None] + (R @ x[2])[None]) for x in M.sh]
                    nq = 4 * n[ok]
                    assert np.abs(nq - np.round(nq)).max(initial=0) < 1e-6
                    key = np.round(nq).astype(int) % Q
                    ln = np.round(16 * (nn[ok] - n[ok]**2 / 2)).astype(int)
                    lab = 0
                    for i, h in enumerate(ch):
                        q = (h[ok] + (g @ aa)[i] / 2) * 8
                        assert np.abs(q - np.round(q)).max(initial=0) < 1e-4
                        lab = lab * 8 + np.round(q).astype(int) % 8
                    cnt = np.bincount((lab * Q + key) * 200 + ln)
                    for z in np.flatnonzero(cnt):
                        (l, kk), x, v = divmod(z // 200, Q), z % 200, cnt[z]
                        chi = []
                        for _ in M.sh:
                            chi.append(int(l % 8))
                            l //= 8
                        d = self.ix.get((c, a, tuple(chi[::-1])))
                        if d is None:                                  # projected out: a shift trivial on the left acts on the right alone
                            assert len(self.ix) < 4 * int(np.prod(M.ord))**2, "no partner"
                            continue
                        acc[d, int(kk), int(x)] = acc.get((d, int(kk), int(x)), 0) + sg * int(v)
        self.cache[key0] = np.array([(*k, v) for k, v in acc.items() if v])
        return self.cache[key0]


def eta(t):
    return np.exp(1j * PI * t / 12) * np.prod(1 - np.exp(2j * PI * t * np.arange(1, 60)))


TOPY = 3.6


def nodes(na=16, nl=14, nu=14):
    g, w = leggauss(na)
    out = []
    for u, wu in zip((g + 1) / 4, w / 4, strict=True):
        lo = np.sqrt(1 - u * u)
        for x, wb in zip(g, w, strict=True):
            y = lo + (1 - lo) * (x + 1) / 2
            out.append((complex(u, y), 2 * wu * wb * (1 - lo) / 2 / y**3, -1))
    us = (np.arange(nu) + .5) / (2 * nu)
    g, w = leggauss(nl)
    for a, b in ((1, 1.7), (1.7, TOPY)):
        for x, wb in zip(g, w, strict=True):
            y = a + (b - a) * (x + 1) / 2
            out += [(complex(u, y), wb * (b - a) / 2 / y**3 / nu, -1) for u in us]
    for i, y in enumerate(np.linspace(2.1, TOPY, 10)):
        out += [(complex(u, y), 0., i) for u in us]
    return out


class Integrator:
    def __init__(self, path):
        from pathlib import Path
        self.n = nodes()
        self.t = np.array([x[0] for x in self.n])
        self.w, self.i = np.array([x[1] for x in self.n]), np.array([x[2] for x in self.n])
        if Path(path).exists():
            self.J = np.load(path)["J"]
        else:
            self.J = np.array([table(t) for t in self.t])
            np.savez(path, J=self.J)
        assert len(self.J) == len(self.t)
        t = self.t
        p = [xy(x) for x in t]
        X, Y, dX, dY = (np.array([x[a][b] for x in p]) for a in (0, 1) for b in (0, 1))
        self.mon = {N: np.array([X**(N - j) * Y**j for j in range(N + 1)]) for N in (22, 24, 26)}
        self.dmon = {N: np.array([X**(N - j) * Y**j * ((N - j) * dX / X + j * dY / Y) for j in range(N + 1)]) for N in (22,)}
        self.pre = t.imag / PI**2 / np.array([eta(x)**24 * np.conj(eta(x))**12 for x in t])
        self.pinv = []
        for h in range(4):                                             # m = h/4 + whole: 8 unknowns (classes h, h + 4, ..), 4 cosets x 3 moments
            cl = np.arange(h, Q, 4)
            A = []
            for j in range(4):
                m = MU[(cl + 8 * j) % Q]
                e = np.exp(.5j * PI * t[:, None, None] * m * m)
                A += [(e * m**q).sum(2) for q in range(3)]
            self.pinv.append(np.linalg.pinv(np.array(A).transpose(1, 0, 2), rcond=1e-14))

    def total(self, f):
        """(integral of f / y^3, coefficient of the massless tail f ~ A y, misfit of the tail; a massless pole, f ~ y^2, shows as misfit)."""
        v = f @ self.w
        ys = np.linspace(2.1, TOPY, 10)
        line = np.array([f[self.i == k].mean() for k in range(10)])
        fun = [lambda y: y] + [lambda y, k=k, p=p: y**(1 + p) * np.exp(-PI * k * (y - 2.1)) for k in (1, 2, 3) for p in (0, 1)]
        C = np.array([z(ys) for z in fun]).T
        c = np.linalg.lstsq(C / ys[:, None], line / ys, rcond=None)[0]
        x, g = leggauss(40)
        z = TOPY + 3 * (x + 1)
        tail = c[0] / TOPY + sum(3 * (g * h(z) / z**3).sum() * q for h, q in zip(fun[1:], c[1:], strict=True))
        return v + tail, c[0], np.abs(C @ c - line).max()

    def left(self, T, data):
        (F, _, _), (Dd, _, _), (H, _, _), sh, mu0 = data
        N = T.nl
        f, d1 = F @ self.mon[N], Dd @ self.mon[N + 2]
        m2 = 2 * (H @ self.mon[N + 4]) + F @ self.dmon[N] * 2 / N
        out = np.zeros((len(self.t), T.D, Q), complex)
        for h in range(4):
            i = np.flatnonzero(mu0 == h)
            if len(i):
                y = np.array([z[s[i]] for s in sh for z in (f, d1, m2)])
                out[:, i, h::4] = np.einsum("nme,edn->ndm", self.pinv[h], y, optimize=True)
        return np.matmul(out, self.J)

    def value(self, T, aJ, H):
        if not len(H):
            return np.zeros(len(self.t))
        lev, ix = np.unique(H[:, 2], return_inverse=True)
        R = np.zeros((T.D * Q, len(lev)))
        np.add.at(R, (H[:, 0] * Q + H[:, 1], ix), H[:, 3])
        rho = R @ np.exp(1j * PI * np.outer(lev / 16, self.t))
        return 4 * ((aJ.reshape(len(self.t), -1) * rho.T.conj()).sum(1) * self.pre).real

    def mass(self, T, w, ks):
        """([m^2 for each right vector k], tails, misfit of the tails, of the counts, of the covariance)."""
        data = T.left(w)
        a = self.left(T, data)
        r = [self.total(self.value(T, a, T.right(k))) for k in ks]
        return [-.5 * x[0] * MASS for x in r], [x[1] for x in r], max(x[2] for x in r), max(x[1] for x in data[:3]), max(x[2] for x in data[:3])

    def energy(self, T):
        """V in M_s^4 and N_b - N_f."""
        F = T.F0[0] if hasattr(T, "F0") else T.forms([np.ones(len(v)) for v in T.vec], 0)[0]
        H = T.right(np.zeros(10), 9.)
        lev, ix = np.unique(H[:, 2], return_inverse=True)
        R = np.zeros((T.D, len(lev)))
        np.add.at(R, (H[:, 0], ix), H[:, 3])
        f = (((F @ self.mon[22]).T * (R @ np.exp(1j * PI * np.outer(lev / 16, self.t))).T.conj()).sum(1) / np.array([eta(x)**24 * np.conj(eta(x))**12 for x in self.t])).real
        n0 = f[self.i == 9].mean()
        return -.5 * (f @ self.w + n0 / (2 * TOPY**2)) / (2 * PI)**4, n0


def scalar_list(M):
    """Massless charged scalars [(sector, w, k0)] (both of a pair)."""
    return [(a, w, np.r_[u, r]) for a, s in M.light().items() for w, u, r, b, el, er, _ in s if b and abs(er) < TOL and el > -.5 and np.abs(r[0]) < .5]
