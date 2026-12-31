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
        M = self.M = B.Mother(int(k))
        _r, d, e, _t, _l = pickle.load(open(B.D + f"good{k}.pkl", "rb"))[int(num)]
        self.s = B.NoSusy(M, d, *e)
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
        return out / (12 * nc)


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


if __name__ == "__main__":
    t0 = time.time()
    globals()[sys.argv[1]](*sys.argv[2:])
    print(round(time.time() - t0), "s")
