# ruff: noqa: B023, E501, E731, E741, I001, N803, N806
r"""build-loop20: one-loop amplitude of the strings of build-nolock (report build-loop20.md)

The turn of the right movers is a shift of the right E6 lattice, so the string is a lattice (22 left; 6 + 4 right) with signs, and every scalar is an exponential:
    Z = 1/|G| sum over sectors (a, b, c) and characters (k, l, m) of  signs x theta functions / (tau2 eta^24 etabar^12),   V = -(M_s/2 pi)^4 I / 2
Every lattice is written with one-dimensional theta functions: E8 = 8 of them (4 spin choices); E6 = 5 + 1.
energy K NUM            : checks (modular invariance, massless count, susy mother = 0) and I
right K NUM             : supercurrent coefficients in the shifted frame, zero-picture vectors of every scalar, checks
masses K NUM [mother]   : I'' of every class of scalars
"""
import itertools
import pickle
import sys
import time

import build_nolock as B
import build_ten as T10
import numpy as np

PI = np.pi


def std8():
    """simple roots of E8 in the coordinates of D8, any order"""
    e = np.eye(8)
    return np.vstack([[e[i] - e[i + 1] for i in range(6)], e[5] + e[6], -.5 * np.ones(8)])


def match(A, C):
    """order o with A[o][:, o] = C"""
    n = len(A)

    def go(o):
        if len(o) == n:
            return o
        for j in range(n):
            if j not in o and all(abs(A[j, x] - C[len(o), y]) < 1e-6 for y, x in enumerate(o)):
                r = go([*o, j])
                if r:
                    return r
        return None
    return go([])


def frame8():
    s = B.E.comp("E8")[1]
    t = std8()
    o = match(s @ s.T, t @ t.T)
    return np.linalg.pinv(s[o]) @ t                                       # row vector x -> x @ frame


T6 = np.array([[1, -1, 0, 0, 0, 0], [0, 1, -1, 0, 0, 0], [0, 0, 1, -1, 0, 0], [0, 0, 0, 1, -1, 0], [0, 0, 0, 1, 1, 0], [-.5, -.5, -.5, -.5, -.5, np.sqrt(3) / 2]])


def frame6(s, one):
    """E6 with simple roots s; coordinates (5 of D5; Y / sqrt 3); one = vectors of class 1"""
    A, t = s @ s.T, T6
    C_ = t @ t.T
    for sg in (1, -1):
        u = t.copy()
        u[:, 5] *= sg
        F = np.linalg.pinv(s[match(A, C_)]) @ u
        Y = one @ F[:, 5] * np.sqrt(3)
        if (np.abs((2 * Y - 2) / 3 - np.round((2 * Y - 2) / 3)) < 1e-6).all():          # class g: 2 Y = 2 g mod 3
            return F
    raise ValueError


class Theta:
    """one-dimensional sums over x = n + al: exp(i pi t x^2 + 2 pi i x (be + p z)), at all the points"""
    def __init__(self, t, z):
        self.t, self.z, self.memo = t, z, {}
        self.im, self.iz = t.imag, z.imag

    def __call__(self, al, be, p, step=1.):
        """sum over x in al + step Z"""
        al = al - step * np.floor(al / step + 1e-9)
        k = round(al * 720720), round(be * 720720), round(p * 720720), step
        if k not in self.memo:
            m = 7 if step == 1 else int(7 / step) + 2
            c = -(p * self.iz / self.im)                                  # centre of the gaussian
            lo, hi = np.floor((c.min() - al) / step) - m, np.ceil((c.max() - al) / step) + m
            out = 0
            for n in np.arange(lo, hi + 1):
                x = al + step * n
                out = out + np.exp(1j * PI * self.t * x * x + 2j * PI * x * (be + p * self.z))
            self.memo[k] = out
        return self.memo[k]


class Loop:
    def __init__(self, k, num, mother=False):
        self.over = 1
        if k == "flip":                                                       # flipped SU(5) x SU(8) string number num of build-onesix: no W, so the sums over b and l count it twice
            from build_choose import flip
            self.s, _ = flip(num)
            M, self.over = self.s.M, 2
            self.s.spectrum = lambda *_a: self.s
        else:
            M = B.Mother(int(k))
            _r, d, e, _t, _l = pickle.load(open(B.D + f"good{k}.pkl", "rb"))[int(num)]
            self.s = B.NoSusy(M, d, *e)
        self.M = M
        self.mother = mother
        F8 = frame8()
        s6 = B.E.comp("E6")[1]
        F6 = frame6(s6, B.short("E6", 1, np.zeros(9)))
        self.FL = np.zeros((33, 22))
        self.FL[0:12, :8], self.FL[12:24, 8:16], self.FL[24:, 16:] = F8, F8, F6
        self.V, self.W, self.D = (x @ self.FL for x in (M.v, M.W, self.s.D))
        assert abs(self.V @ self.V - M.V2) < 1e-6 and abs(self.W @ self.W - M.W2) < 1e-6 and abs(self.V @ self.W - M.VW) < 1e-6
        _, _, e6, c6, r6 = T10.lat()
        S = T10.simple(r6, np.random.default_rng(3).normal(size=6))
        self.SR = S
        self.FR = frame6(S, e6[c6 == 1])
        self.x = np.linalg.solve(S, np.ones(6)) / 6
        self.X = self.x @ self.FR
        self.v, self.f = np.array([0, 1, 1, -2]) / 6, np.array([1., 0, 0, 0])

    def e6(self, th, g, shift, be, p):
        """class g of E6*, moved by shift; be: phase vector; p: vector of the insertion"""
        out = 0
        for hf in (0, .5):
            for ep in (0, 1):
                t = 1.
                for i in range(5):
                    t = t * th(shift[i] + hf, be[i] + ep / 2, p[i]) * np.exp(-1j * PI * ep * shift[i])
                Y = g % 3 if hf == 0 else (g + 1.5) % 3                    # x6 = Y / sqrt 3, Y in Y0 + 3 Z
                y = shift[5] * np.sqrt(3)
                t = t * self.u1(th, Y + y, be[5], p[5], ep) * np.exp(-1j * PI * ep * y)
                out = out + t / 2 * (1 if hf == 0 else (-1)**ep)              # sum of the five + Y even, or odd for the spinors
        return out

    def u1(self, th, Y, be, p, ep):
        r = np.sqrt(3)
        return th(Y / r, be + ep * r / 2, p, r)

    def e8(self, th, shift, be, p):
        out = 0
        for hf in (0, .5):
            for ep in (0, 1):
                t = 1.
                for i in range(8):
                    t = t * th(shift[i] + hf, be[i] + ep / 2, p[i]) * np.exp(-1j * PI * ep * shift[i])
                out = out + t / 2
        return out

    def so8(self, th, shift, be, p):
        """odd vectors with +, spinors of even sum with -"""
        out = 0
        for hf in (0, .5):
            for ep in (0, 1):
                t = 1.
                for i in range(4):
                    t = t * th(shift[i] + hf, be[i] + ep / 2, p[i]) * np.exp(-1j * PI * ep * shift[i])
                out = out + t / 2 * ((-1)**ep if hf == 0 else -1)
        return out

    def total(self, tau, z, p, Ps):
        """sum over the whole string of signs q^(l^2/2) qbar^(L^2/2) exp 2 pi i (z p.l - zbar P.L), for every (P, weight) of Ps added; arrays tau, z"""
        M, s = self.M, self.s
        e1, e2 = s.e
        lt, rt = Theta(tau, z), Theta(-tau.conj(), -z.conj())
        nc = 1 if self.mother else 2
        out = np.zeros(tau.shape, complex)
        PK = [(np.r_[P[:6]], P[6:], w) for P, w in Ps]
        for a, b, c in itertools.product(range(6), range(2), range(nc)):
            aa = a if a < 4 else a - 6
            sh = aa * self.V + b * self.W + c * self.D
            sR, sv = aa * self.X, aa * self.v + c * self.f
            for k, l, m in itertools.product(range(6), range(2), range(nc)):
                be = k * self.V + l * self.W + m * self.D
                bR, bv = -k * self.X, -k * self.v - m * self.f
                ph = k * (aa / 2 * (self.x @ self.x + self.v @ self.v) - aa * M.V2 / 2 + b * M.z / 2 + c * e1 / 2) \
                    + l * (-b * M.W2 / 2 - aa * M.VW + aa * M.z / 2 + c * e2 / 2) \
                    + m * (c / 2 - c * s.d2 / 2 - aa * s.Vd - b * s.Wd + aa * e1 / 2 + b * e2 / 2)
                lef = self.e8(lt, sh[:8], be[:8], p[:8]) * self.e8(lt, sh[8:16], be[8:16], p[8:16]) * np.exp(2j * PI * ph)
                for g in range(3):
                    L = lef * self.e6(lt, g, sh[16:], be[16:], p[16:])
                    R = 0
                    for PE, Pr, w in PK:
                        R = R + w * self.e6(rt, g, sR, bR, PE) * self.so8(rt, sv, bv, Pr)
                    out += L * R
        return out / (12 * nc * self.over)


def eta(t):
    q = np.exp(2j * PI * t)
    out = np.exp(2j * PI * t / 24)
    for n in range(1, 40):
        out = out * (1 - q**n)
    return out


ZERO = [(np.zeros(10), 1.)]


def Zfun(S, tau):
    """Z(tau) without the measure dtau^2/tau2^2"""
    tau = np.atleast_1d(np.asarray(tau, complex))
    return S.total(tau, 0 * tau, np.zeros(22), ZERO) / (tau.imag * eta(tau)**24 * eta(tau).conj()**12)


def points(nx=8, ny=6, top=1.2, NX=12, NY=14, Y=4.):
    """tau points and weights for int_F d^2tau/tau2^2 f, half of the domain (real part doubled); up to Y"""
    gx, wx = np.polynomial.legendre.leggauss(nx)
    gy, wy = np.polynomial.legendre.leggauss(ny)
    T, W = [], []
    for x, w in zip((gx + 1) / 4, wx / 4, strict=True):
        lo = np.sqrt(1 - x * x)
        for y, u in zip(lo + (gy + 1) / 2 * (top - lo), wy / 2 * (top - lo), strict=True):
            T.append(x + 1j * y)
            W.append(2 * w * u / y**2)
    gu, wu = np.polynomial.legendre.leggauss(NY)
    U = []
    for u, w in zip(1 / Y + (gu + 1) / 2 * (1 / top - 1 / Y), wu / 2 * (1 / top - 1 / Y), strict=True):
        for i in range(NX):
            T.append((i + .5) / NX - .5 + 1j / u)
            W.append(w / NX)
            U.append(u)
    return np.array(T), np.array(W)


def energy(k, num):
    for mo in (True, False):
        S = Loop(k, num, mo)
        t = .23 + 1.07j
        z = Zfun(S, [t, t + 1, -1 / t, .11 + 1.3j])
        print("mother" if mo else "divided", "Z(t), Z(t + 1), Z(-1/t):", np.round(z[:3], 8), "other point", np.round(z[3], 8), flush=True)
        if mo:
            continue
        for y in (2., 3., 4.):
            x = (np.arange(24) + .5) / 24 - .5
            print("   tau2", y, "tau2 x average of Z:", np.round((Zfun(S, x + 1j * y) * y).mean(), 6), flush=True)
        for q in (dict(), dict(nx=12, ny=10, NX=16, NY=20)):
            T, W = points(**q)
            f = Zfun(S, T)
            I = (f * W).sum().real
            print("   points", len(T), "I up to tau2 = 4:", round(I, 6), flush=True)


def current():
    """supercurrent in the shifted frame: a Cartan subalgebra of E6 on which the shift rho/6 acts as the turn.  Returns the roots (coordinates of T10.lat), and |c|^2 of root r in the piece that goes with one unit +-e_i of plane i"""
    _, _, e6, c6, r6 = T10.lat()
    S = T10.simple(r6, np.random.default_rng(3).normal(size=6))
    x = np.linalg.solve(S, np.ones(6)) / 6
    n = len(r6)
    co = np.round(r6 @ np.linalg.inv(S)).astype(int)
    A = np.round(S @ S.T).astype(int)
    eps = np.tril(A, -1) + np.eye(6, dtype=int)                           # cocycle (-1)^(a eps b)
    sg = lambda a, b: (-1)**int(co[a] @ eps @ co[b])
    key = {tuple(c): i for i, c in enumerate(co)}
    # adjoint: basis E_r (72) then the six Cartan directions
    f = np.zeros((n + 6, n + 6, n + 6))
    for a in range(n):
        for h in range(6):
            f[n + h, a, a] = r6[a, h]
            f[a, n + h, a] = -r6[a, h]
        for b in range(n):
            s = tuple(co[a] + co[b])
            if s in key:
                f[a, b, key[s]] = sg(a, b)
            elif not any(s):
                f[a, b, n:] = r6[a] * sg(a, b)
    # hermitian conjugate: E_r -> eta_r E_-r with [E_r, E_r^+] = r.H
    neg = np.array([key[tuple(-c)] for c in co])
    et = np.array([sg(a, neg[a]) for a in range(n)])

    def dag(X):
        Y = np.zeros_like(X)
        Y[neg] = X[:n].conj() * et
        Y[n:] = X[n:].conj()
        return Y
    br = lambda X, Y: np.einsum("abc,a,b->c", f, X, Y)
    J = np.random.default_rng(1).normal(size=(3, n + 6))
    assert np.abs(br(br(J[0], J[1]), J[2]) + br(br(J[1], J[2]), J[0]) + br(br(J[2], J[0]), J[1])).max() < 1e-9
    gr = np.round(6 * (r6 @ x)).astype(int) % 6
    rng = np.random.default_rng(7)
    X = np.zeros(n + 6, complex)
    X[np.flatnonzero(gr == 1)] = rng.normal(size=(gr == 1).sum()) + 1j * rng.normal(size=(gr == 1).sum())
    for i in range(20000):  # noqa: B007
        G = br(X, dag(X))
        if np.abs(G).max() < 1e-12:
            break
        X = X - .02 * br(G, X)
    ad = lambda Y: np.einsum("abc,a->cb", f, Y)
    N = np.vstack([ad(X), ad(dag(X))])
    u, sv, vt = np.linalg.svd(N)
    H = vt[(sv > 1e-8).sum():].conj()
    out = {}
    print("least vector after", i, "steps, size", np.linalg.norm(X), "| centraliser", len(H), "| grades of roots", np.bincount(gr))
    for plane, g in (((1, 2), 1), ((3,), 4)):
        for sgn in (1, -1):
            gg = g * sgn % 6
            P = np.zeros((n + 6, n + 6))
            P[np.flatnonzero(gr == gg), np.flatnonzero(gr == gg)] = 1
            u, s_, _ = np.linalg.svd((H @ P).T)
            B_ = u[:, :(s_ > 1e-6).sum()]
            assert B_.shape[1] == len(plane), B_.shape
            for j, pl in enumerate(plane):
                out[pl, sgn] = B_[:n, j]
    # conjugate pieces must be conjugate vectors
    for pl in (1, 2, 3):
        out[pl, -1] = dag(np.r_[out[pl, 1], np.zeros(6)])[:n]
        w = (np.abs(out[pl, 1])**2) @ r6
        print("plane", pl, "norm", np.linalg.norm(out[pl, 1]).round(6), "roots", int((np.abs(out[pl, 1]) > 1e-9).sum()), "| sum |c|^2 root", np.abs(w).max().round(9))
    return S, r6, out


def picture(K, r, r6, cur, x):
    """zero-picture vectors of the scalar with right vectors K, r (6 + 4): {(K', r'): coefficient}, weights normalised"""
    v = np.array([0, 1, 1, -2]) / 6
    out = []
    for (pl, _sg), c in cur.items():
        # psi with unit -sg e_pl must go with grade so that the product is neutral: b.x + g v = whole
        for i in np.flatnonzero(np.abs(c) > 1e-9):
            for g in (1, -1):
                if abs((q := r6[i] @ x + g * v[pl]) - round(q)) > 1e-6:
                    continue
                e = np.zeros(4)
                e[pl] = g
                K1, r1 = K + r6[i], r + e
                if abs(K1 @ K1 + r1 @ r1 - 2) < 1e-6:
                    out.append((np.r_[K1, r1], abs(c[i])**2, c[i]))
    n = sum(w for _, w, _ in out)
    return [(P, w / n) for P, w, _ in out], n


def scalars(S):
    """massless scalars: left vector (33), right vectors (K, r) and sector, from the labels of build_nolock"""
    p, lab, sec = S.s.out["s"]
    return p, np.c_[lab[:, :6] / 6 @ np.linalg.inv(S.SR).T, np.zeros(len(p)), lab[:, 6:] / 6], sec


def right(k, num):
    S = Loop(k, num)
    S.s.spectrum()
    SR, r6, cur = current()
    assert np.allclose(SR, S.SR)
    p, R, sec = scalars(S)
    print("scalars", len(p), "norms left", np.unique(np.round((p**2).sum(1), 6)), "right", np.unique(np.round((R**2).sum(1), 6)))
    seen = {}
    for i in range(len(p)):
        key = tuple(np.round(R[i], 5))
        if key not in seen:
            seen[key] = Ps, n = picture(R[i, :6], R[i, 6:], r6, cur, S.x)
            m = sum(w * P for P, w in Ps)
            print("sector", sec[i], "| zero-picture terms", len(Ps), "norm of the sum", round(n, 5), "| mean vector", np.abs(m).max().round(8), flush=True)


def theta1(z, t):
    """theta1(z) / theta1'(0)"""
    a, b = 0, 0
    for n in range(-9, 10):
        q = (-1.)**n * np.exp(1j * PI * t * (n + .5)**2)
        a, b = a + q * np.exp(2j * PI * (n + .5) * z), b + q * 2j * PI * (n + .5)
    return a / b


def pe(z, t):
    """wp + G2hat = -(log theta1)'' - pi / tau2, by the series in q"""
    w = np.exp(2j * PI * z)
    s = w / (1 - w)**2
    for n in range(1, 25):
        q = np.exp(2j * PI * t * n)
        s = s + q * w / (1 - q * w)**2 + q / w / (1 - q / w)**2
    return -4 * PI**2 * s - PI / t.imag


def e2(t):
    return 1 - 24 * sum(n * np.exp(2j * PI * t * n) / (1 - np.exp(2j * PI * t * n)) for n in range(1, 40))


class Grid:
    """all the points (tau, z) in one array: for each tau, z = 0, three points next to 0 and half of an offset grid of the cell"""
    def __init__(self, n1=12, n2=24, tail=4., **kw):
        self.T, self.W = points(Y=tail, **kw)
        x = (np.arange(12) + .5) / 12 - .5
        self.T, self.W = np.r_[self.T, x + 1j * tail], np.r_[self.W, np.ones(12) / 12 / tail]      # beyond the last point the integrand is taken constant
        s1, s2 = np.meshgrid((np.arange(n1) + .5) / n1, (np.arange(n2 // 2) + .5) / n2, indexing="ij")
        self.d, self.n = 2e-3, 4 + s1.size
        Z = [np.r_[0, self.d, 1j * self.d, (1 + 1j) / np.sqrt(2) * self.d, (s1 + t * s2).ravel()] for t in self.T]
        self.z, self.tau = np.concatenate(Z), np.repeat(self.T, self.n)
        self.eta = eta(self.T)**24 * eta(self.T).conj()**12
        zz, tt = self.z.reshape(-1, self.n)[:, 4:], self.T[:, None]
        self.th, self.pe = np.abs(theta1(zz, tt))**-4., pe(zz, tt)

    def total(self, S, Sk):
        """I'' (main, contact) from the sums S (zero picture, weights added) and Sk (vector K, r) over the points; S = s0 + a z^2 + b zbar^2 + c |z|^2 near 0"""
        S, Sk, t2, d2 = S.reshape(-1, self.n), Sk.reshape(-1, self.n), self.T.imag, self.d**2
        s0 = S[:, 0]
        c, ck = ((x[:, 1] + x[:, 2] - 2 * x[:, 0]) / 2 / d2 for x in (S, Sk))
        ab, am = (S[:, 1] - S[:, 2]) / 2 / d2, (S[:, 3] - s0 - c * d2) / 1j / d2
        self.c = np.abs(c / self.eta).max()                                # must vanish: no simple pole in the zero picture
        a, b = (ab + am) / 2, (ab - am) / 2
        R = self.th * S[:, 4:] - s0[:, None] * np.abs(self.pe)**2 - (a + PI / t2 * s0)[:, None] * self.pe.conj() - (b + PI / t2 * s0)[:, None] * self.pe
        J = t2 * R.mean(1) - PI**2 / t2 * s0
        main, cont = J / PI**2 / self.eta, -ck / PI / self.eta
        return (main * self.W).sum(), (cont * self.W).sum(), main, cont


class Blocks:
    """left and right sums by sector on a grid, right ones kept"""
    def __init__(self, S, G):
        self.S, self.G, self.lt, self.rt = S, G, Theta(G.tau, G.z), Theta(-G.tau.conj(), -G.z.conj())
        self.nc = 1 if S.mother else 2

    def right(self, Ps):
        S, out = self.S, {}
        for a, c, k, m in itertools.product(range(6), range(self.nc), range(6), range(self.nc)):
            aa = a if a < 4 else a - 6
            sR, sv, bR, bv = aa * S.X, aa * S.v + c * S.f, -k * S.X, -k * S.v - m * S.f
            for g in range(3):
                out[a, c, k, m, g] = sum(w * S.e6(self.rt, g, sR, bR, P[:6]) * S.so8(self.rt, sv, bv, P[6:]) for P, w in Ps)
        return out

    def join(self, p, Rs):
        """sum over the string for the left vector p and each right table; also the second moment of p.l"""
        S, M, s = self.S, self.S.M, self.S.s
        e1, e2_ = s.e
        out = [0] * len(Rs)
        for a, b, c, k, l, m in itertools.product(range(6), range(2), range(self.nc), range(6), range(2), range(self.nc)):
            aa = a if a < 4 else a - 6
            sh, be = aa * S.V + b * S.W + c * S.D, k * S.V + l * S.W + m * S.D
            ph = k * (aa / 2 * (S.x @ S.x + S.v @ S.v) - aa * M.V2 / 2 + b * M.z / 2 + c * e1 / 2) + l * (-b * M.W2 / 2 - aa * M.VW + aa * M.z / 2 + c * e2_ / 2) \
                + m * (c / 2 - c * s.d2 / 2 - aa * s.Vd - b * s.Wd + aa * e1 / 2 + b * e2_ / 2)
            lef = S.e8(self.lt, sh[:8], be[:8], p[:8]) * S.e8(self.lt, sh[8:16], be[8:16], p[8:16]) * np.exp(2j * PI * ph) / (12 * self.nc * S.over)
            for g in range(3):
                L = lef * S.e6(self.lt, g, sh[16:], be[16:], p[16:])
                for i, R in enumerate(Rs):
                    out[i] = out[i] + L * R[a, c, k, m, g]
        return out


def test(k, num, mother="1", n1="8", n2="16", nx="5", ny="3", NX="8", NY="6", tail="3", few="6"):
    """decisive check: in the string with superpartners the mass must be proportional to the charge under the anomalous U(1)"""
    mo = mother == "1"
    S = Loop(k, num, mo)
    S.s.spectrum(not mo)
    _, r6, cur = current()
    G = Grid(int(n1), int(n2), float(tail), nx=int(nx), ny=int(ny), NX=int(NX), NY=int(NY))
    Bl = Blocks(S, G)
    p, R, sec = scalars(S)
    tr = S.s.out["f"][0].sum(0) @ S.FL
    q = p @ S.FL @ tr
    print("points", len(G.z), "| trace of the charges", np.linalg.norm(tr).round(4), "| charges p.t", np.unique(q.round(3)), flush=True)
    seen, t0 = set(), time.time()
    for i in np.argsort(-np.abs(q), kind="stable"):
        key = tuple(sec[i]), round(q[i], 3)
        if key in seen:
            continue
        seen.add(key)
        Ps, _ = picture(R[i, :6], R[i, 6:], r6, cur, S.x)
        S.fr = None
        fr = lambda P: np.r_[P[:6] @ S.FR, P[6:]]
        S1, S2 = Bl.join(p[i] @ S.FL, [Bl.right([(fr(P), w) for P, w in Ps]), Bl.right([(fr(R[i]), 1.)])])
        m, c, *_ = G.total(S1, S2)
        print("sector", sec[i], "p.t", round(q[i], 4), "I'' main", np.round(m, 4), "contact", np.round(c, 4), "| total", round((m + c).real, 4), "| sum / p.t", round((m + c).real / q[i], 6) if abs(q[i]) > 1e-6 else "-", "| pole", f"{G.c:.1e}", round(time.time() - t0), "s", flush=True)
        if len(seen) >= int(few):
            break


def classes(S):
    """scalars gathered by gauge multiplet and right vector, one of each complex pair: list of (index of the highest weight, members, name)"""
    from build_noexo_string import dim
    p, R, sec = scalars(S)
    hi = np.all([(p @ r.T > -1e-6).all(1) for _, r, _ in S.s.G], axis=0)
    al = np.vstack([r for _, r, _ in S.s.G])
    rest = np.round(72 * (p - p @ np.linalg.pinv(al) @ al)).astype(int)
    out = []
    for i in np.flatnonzero(hi):
        w = (rest == rest[i]).all(1) & (np.abs(R - R[i]).max(1) < 1e-6)
        n = np.prod([dim(r, p[i]) for _, r, _ in S.s.G])
        assert w.sum() == n, (w.sum(), n)
        out.append((i, np.flatnonzero(w), " ".join(f"{m}@{x}:{dim(r, p[i])}" for m, r, x in S.s.G if (r @ p[i] > 1e-6).any()) or "1"))
    return p, R, sec, out


def count(k, num):
    S = Loop(k, num)
    S.s.spectrum()
    p, R, sec, cl = classes(S)
    print("scalars", len(p), "multiplets", len(cl), "right vectors", len({tuple(np.round(r, 4)) for r in R}))
    h = R[:, 7:].sum(1)
    print("helicity sums", np.unique(np.round(h, 4), return_counts=True))
    import collections
    print(collections.Counter((tuple(int(x) for x in sec[i]), nm) for i, _, nm in cl))


def masses(k, num, part="0", parts="1", n1="8", n2="16", nx="5", ny="3", NX="8", NY="6", tail="3", only=""):
    """I'' of every multiplet (one of each conjugate pair); positive I'' = negative mass squared: m^2 / (g^2 M_s^2) = - I'' / (128 pi^4)"""
    S = Loop(k, num)
    S.s.spectrum()
    p, R, sec, cl = classes(S)
    _, r6, cur = current()
    G = Grid(int(n1), int(n2), float(tail), nx=int(nx), ny=int(ny), NX=int(NX), NY=int(NY))
    Bl = Blocks(S, G)
    tr = S.s.out["f"][0].sum(0)
    key = lambda v: tuple(np.round(v, 4) + 0.)
    pos = {(key(p[i]), key(R[i])): i for i in range(len(p))}
    done, todo = set(), []
    for i, mem, nm in cl:
        if i not in done:
            done |= {int(x) for x in mem} | {pos[key(-p[x]), key(-R[x])] for x in mem}
            todo.append((key(R[i]), int(i), [int(x) for x in mem], [pos[key(-p[x]), key(-R[x])] for x in mem], nm))
    todo.sort(key=lambda z: z[0])
    todo = todo[int(part)::int(parts)] if int(parts) > 1 else todo
    if only:
        ask = {int(x) for x in only.split(",")}
        todo = [z for z in todo if ask & ({z[1]} | set(z[2]) | set(z[3]))]
    print("multiplets", len(todo), "scalars covered", len(done), "points", len(G.z), flush=True)
    fr, last, out, t0 = (lambda P: np.r_[P[:6] @ S.FR, P[6:]]), None, [], time.time()
    for kR, i, mem, con, nm in todo:
        if kR != last:
            Ps, _ = picture(R[i, :6], R[i, 6:], r6, cur, S.x)
            Bl.rt.memo.clear()
            tab, last = [Bl.right([(fr(P), w) for P, w in Ps]), Bl.right([(fr(R[i]), 1.)])], kR
        Bl.lt.memo.clear()
        m, c, *_ = G.total(*Bl.join(p[i] @ S.FL, tab))
        m2 = -(m + c).real / (128 * PI**4)
        out.append(dict(i=i, members=mem, conj=con, name=nm, sector=tuple(int(x) for x in sec[i]), main=m.real, contact=c.real, m2=m2, pt=float(p[i] @ tr), hel=float(R[i, 7:].sum())))
        print(i, out[-1]["sector"], nm, "| p.t", round(out[-1]["pt"], 2), "helicity", round(out[-1]["hel"], 2), "| main", round(m.real, 2), "contact", round(c.real, 2), "| m^2 / g^2 M_s^2", round(m2, 5), "|", round(time.time() - t0), "s", flush=True)
        pickle.dump(out, open(f"local/loop20/masses_{k}_{num}_{n1}_{part}.pkl", "wb"))


def same(*names):
    """Z at two points and massless content of several strings K:NUM"""
    for nm in names:
        S = Loop(*nm.split(":"))
        z = Zfun(S, [.23 + 1.07j, .11 + 1.3j])
        s = S.s.spectrum()
        n = [len(s.out[q][0]) for q in "fsv"]
        rank = 22
        print(nm, "V", S.M.V, "signs", s.e, "2d", np.unique(np.round(2 * s.D, 3)).tolist()[:4], "| Z", np.round(z, 6), "| fermions, scalars, vectors", n, "bosons - fermions", n[1] + 2 * (n[2] + rank) + 4 - 2 * n[0], "| group", "+".join(sorted(f"{x}" for x, _, w in s.G)), flush=True)


def fine(k, num, only="254,471,18,227,440,327,22,67,443,467"):
    """the masses that decide, moving one thing at a time: step of the differences near z = 0, z grid, tau grid, height of the tail (with a tail at 4 and a step of 2e-3 round-off spoils everything: exp(8 pi) x 1e-16 / d^2)"""
    S = Loop(k, num)
    S.s.spectrum()
    p, R, _sec, _cl = classes(S)
    _, r6, cur = current()
    fr = lambda P: np.r_[P[:6] @ S.FR, P[6:]]
    base, more = dict(nx=5, ny=3, NX=8, NY=6), dict(nx=7, ny=4, NX=12, NY=8)
    for nm, n1, n2, tail, d, kw in (("table with step 5e-3", 8, 16, 3., 5e-3, base), ("z grid 12 x 24", 12, 24, 3., 5e-3, base), ("tau grid", 8, 16, 3., 5e-3, more), ("tail 2.5", 8, 16, 2.5, 5e-3, base), ("tail 3.5", 8, 16, 3.5, 1.5e-2, base)):
        G = Grid(n1, n2, tail, **kw)
        G.z.reshape(-1, G.n)[:, 1:4] *= d / G.d
        G.d = d
        Bl = Blocks(S, G)
        for i in map(int, only.split(",")):
            Bl.lt.memo.clear()
            Bl.rt.memo.clear()
            Ps, _ = picture(R[i, :6], R[i, 6:], r6, cur, S.x)
            m, c, *_ = G.total(*Bl.join(p[i] @ S.FL, [Bl.right([(fr(P), w) for P, w in Ps]), Bl.right([(fr(R[i]), 1.)])]))
            print(nm, "|", i, "main", round(m.real, 2), "contact", round(c.real, 2), "| m^2 / g^2 M_s^2", round(-(m + c).real / (128 * PI**4), 5), flush=True)


if __name__ == "__main__":
    t0 = time.time()
    globals()[sys.argv[1]](*sys.argv[2:])
    print(round(time.time() - t0), "s")
