# ruff: noqa: E501, E741
r"""One-loop mass of the twisted scalars of the D = 8, order 3 string at ANY point of its nine-dimensional space  (task origin-19, point 2).

Twisted scalars (243, by the Heisenberg group of translations they have one common mass at every point).  On the torus with two twist fields the momentum of the lattice N (signature (18, 2))
runs with a new modulus T(z), the period of the triple cover:
    F(z) = (1/3) sum_{a,b mod 3} G(z + a tau + b),   G = U(z) sum_{p in N} q_T^{p_L^2/2} conj( q_T^{p_R^2/2} (c0 + c1 p_R^2 + c2 p_R^4) ).
U and c do not know the point of the space.  They follow from the letters at SU(9)^2 x U(1)^2, where N = E8 + E8 + (A2 + A2(-1)); then the point SU(3)^9 is a prediction (control).
T: c(T)/a(T) = Theta_{A2+1}(z p)/Theta_{A2}(z p), a and c the cubic theta functions.
Run: python FILE [check | masses | nine | shells]
"""
import itertools
import sys

import e6_vacuum_energy as ve
import numpy as np
from e6_z6i_twopoint import th1x
from nosusy_z3_masses import FAC, plane, theta1
from nosusy_z3_model import AL, WL
from origin18_masses import A8, Golay, func
from scipy.special import hyp2f1

PI = np.pi

RHO = (AL[0] + AL[1]) / 3                                              # turn of a plane as a shift: norm 2/9
Z3 = np.zeros(3)


def cubic(T):
    """[Theta_{A2 + k w}(T)], k = 0, 1 (1 and 2 are equal), and the same with x^2 inserted."""
    m = np.arange(-14, 15)
    a, b = (x.ravel() for x in np.meshgrid(m, m, indexing="ij"))
    out = []
    for k in (0, 1):
        x = a[:, None] * AL[0] + b[:, None] * AL[1] + k * WL
        n = np.round(3 * (x * x).sum(1)) / 3
        u, c = np.unique(n[n < 40], return_counts=True)
        q = np.exp(1j * PI * np.asarray(T)[..., None] * u)
        out.append(((q * c).sum(-1), (q * c * u).sum(-1), (q * c * u * u).sum(-1)))
    return out


def cusp_period(s):
    """T from a small s = c(T)/a(T), in the nome u = exp(2 pi i T/3): s = u (3 + 3 u^3 + 6 u^6 + 6 u^12)/(1 + 6 u^3 + 6 u^9 + 6 u^12)  (inversion proposed by Astra, R2424)."""
    u = s / 3
    for _ in range(4):
        u = s * (1 + 6 * u**3 + 6 * u**9 + 6 * u**12) / (3 + 3 * u**3 + 6 * u**6 + 6 * u**12)
    return 3 * np.log(u) / (2j * PI)


def modulus(s):
    """T from s = c(T)/a(T) (c with 3 q^(1/3) + ...), modulo Gamma(3), and the RELATIVE residual of s.
    For |s| < .02 the hypergeometric formula loses the digits of 1 - (1 - s^3), so there the nome is inverted directly (R2424, corrected in integration 43)."""
    s = np.asarray(s, complex)
    small = np.abs(s) < .02
    T = np.empty(s.shape, complex)
    if small.any():
        T[small] = cusp_period(s[small])
    if not small.all():
        T[~small] = far_period(s[~small])
    return T, np.abs(ratio(T) / s - 1)


def far_period(s):
    x = s**3
    T = 1j / np.sqrt(3) * hyp2f1(1 / 3, 2 / 3, 1, 1 - x) / hyp2f1(1 / 3, 2 / 3, 1, x)
    # cube root: T -> T + n; the series is safe after T -> -1/T for small Im T, so compare there
    best, err = T, np.full(T.shape, np.inf)
    for n in (-1, 0, 1):
        e = np.abs(ratio(T + n) - s)
        best, err = np.where(e < err, T + n, best), np.minimum(e, err)
    for _ in range(4):                                                 # Newton
        h = 1e-4 * best.imag
        f = ratio(best) - s
        step = f * 2 * h / (ratio(best + h) - ratio(best - h))
        best = best - np.where(np.abs(step) < .2 * best.imag, step, 0)
    return best


def ratio(T):
    T = np.asarray(T, complex)
    n = np.round(T.real)                                               # c/a has q^(1/3): T + 1 multiplies it by exp(2 pi i/3)
    T = T - n
    lo = T.imag < .6
    c = cubic(np.where(lo, -1 / T, T))
    a, b = c[0][0], c[1][0]
    return np.where(lo, (a - b) / (a + 2 * b), b / a) * np.exp(2j * PI * n / 3)       # Weil representation of A2


S3 = np.array([[1, 2], [1, -1]]) / np.sqrt(3)                         # Weil representation on the classes 0 and +-1


def blocks(z, tau):
    """At the points z (not reduced): T, U = [Theta_A2(z rho)/Theta_A2(T)]^9 / (theta_1(z)/theta_1')^2 / eta^24, and the right polynomial c0 + c1 p_R^2 + c2 p_R^4 (before the
    conjugation, divided by the same theta_1^2 and eta^12).  Twisted vertex: tau = (dX)_{-1/3} sigma in the picture -1, <tau tau-bar> = g + w p^2; in the picture 0
    sigma e^{4iH/3} (third letter) and (dX)^2_{-1/3} sigma e^{-2iH/3} (letters 1, 2): 2 g^2 + 4 g w p^2 + w^2 p^4."""
    z = np.asarray(z, complex).ravel()
    pl = plane(AL, WL, z[:, None] * RHO, tau, Z3, Z3)
    T, err = modulus(pl[1] / pl[0])
    assert err.max() < 1e-7, err.max()                                 # relative residual
    th = thetas(T)
    det = th[0][0] * th[1][1] - th[1][0] * th[0][1]
    J = ((0, 1), (0, -1), (.5, 1))

    def letters(m, st):
        """[class 0, class 1] of the right letters with sources m_a z (in units 1/sqrt3) and spin weights st."""
        val = {(a, c): [th1x(h, s, m[a] * z, 3 * tau, (0, 1 / 3, -1 / 3)[c], 0) * (-1 if s < 0 and c else 1) for h, s in J] for a in range(3) for c in range(3)}
        return [sum(st[i] * val[0, j % 3][i] * val[1, (j + k) % 3][i] * val[2, (j + 2 * k) % 3][i] for j in range(3) for i in range(3)) for k in (0, 1)]
    p = letters((1, 1, -1), (1, 0, 0))                                 # the same for every spin structure
    g, w = (p[0] * th[1][1] - p[1] * th[0][1]) / det, (p[1] * th[0][0] - p[0] * th[1][0]) / det
    def spins(x):
        """(1/2) sum_s (+-) theta_s(x) theta_s(0)^3 / theta_3(x) with the sign convention of th1x, (i theta_1(x/2))^4 / theta_3(x): the sum over spins done by Jacobi, so nothing large cancels at large tau_2."""
        return th1x(.5, -1, x / 2, tau, 0, 0)**4 / th1x(0, 1, x, tau, 0, 0) / 3
    f3, f1 = spins(4 * z / 3), spins(2 * z / 3)                        # charge of the plane fermion 4/3 and -2/3
    r3, r1, r2 = letters((1, 1, 2), (f3, 0, 0)), letters((-2, 1, -1), (f1, 0, 0)), letters((1, -2, -1), (f1, 0, 0))
    u = r3[0] / th[0][0]
    q = [2 * g * g * th[k][0] + 4 * g * w * th[k][1] + w * w * th[k][2] for k in (0, 1)]
    v = [(r1[k] + r2[k]) / q[k] for k in (0, 1)]
    blocks.err = max(np.abs(r3[1] / r3[0] * th[0][0] / th[1][0] - 1).max(), np.abs(v[1] / v[0] - 1).max())
    t2 = theta1(z, tau)**2
    e = complex(np.asarray(ve.eta(tau)).ravel()[0])
    f = 1 / t2 / e**12
    return T, (pl[0] / th[0][0])**9 / t2 / e**24, ((u + 2 * v[0] * g * g) * f, 4 * v[0] * g * w * f, v[0] * w * w * f)


def thetas(T):
    """[Theta_k, sum x^2 q^(x^2/2), sum x^4 q^(x^2/2)] of the classes k = 0, 1 of A2, also for small Im T."""
    T = np.asarray(T, complex)
    n = np.round(T.real)
    T, w = T - n, np.exp(2j * PI * n / 3)
    lo = T.imag < .6
    x = np.where(lo, -1 / T, T)
    c = np.array(cubic(x))                                             # (class, insertion, points)
    out = c.copy()
    v0, v1, v2 = (np.tensordot(S3, c[:, i], 1) for i in range(3))
    k = 1 / (1j * PI)                                                  # Theta_k(T) = -i x S Theta(x), and x^2 inserted = (1/pi i) d/dT
    out[:, 0] = np.where(lo, -1j * x * v0, c[:, 0])
    out[:, 1] = np.where(lo, -1j * (x**3 * v1 + x**2 * k * v0), c[:, 1])
    out[:, 2] = np.where(lo, -1j * (x**5 * v2 + 4 * x**4 * k * v1 + 2 * x**3 * k * k * v0), c[:, 2])
    out[1] = out[1] * w
    return out


def su39(th):
    """[left theta function that goes with the right class k] at the point SU(3)^9: N = E6^3 + A2(-1) glued by the tetracode."""
    t, c = th[0][0], th[1][0]
    e0, e1 = t**3 + 2 * c**3, 3 * t * c**2
    return e0**3 + 2 * e1**3, 3 * e0 * e1**2


def su99(th):
    """The same at SU(9)^2 x U(1)^2: N = E8 + E8 + (A2 + A2(-1))."""
    t, c = th[0][0], th[1][0]
    e4 = t**4 + 8 * t * c**3
    return e4**2 * t, e4**2 * c


def check(tau=.13 + 1.07j):
    z = np.array([.21 + .17j, .37 + .05j, -.12 + .4j, .43 + .33j])
    for S in (A8(), Golay()):
        sc = [x for x in S.scalars if x[0] == (1, 1, -1)][:1]
        F = func(S, sc, z, tau)[:, 0]
        tot = 0
        for a in range(3):
            for b in range(3):
                T, U, co = blocks(z + a * tau + b, tau)
                th = thetas(T)
                rr = [np.conj(sum(co[i] * th[k][i] for i in range(3))) for k in (0, 1)]
                L = (su39 if S.name == "SU(3)^9" else su99)(th)
                N = L[0] * rr[0] + 2 * L[1] * rr[1]
                tot = tot + U * N / tau.imag**3 / 3
        print(S.name, "F from the letters", F.round(6), "ratio", (tot / F).round(8))


def reduced(z, tau):
    """x = T moved to the fundamental domain, and U~, c~ with  G = U~ sum_p q_x^A conj( q_x^B (c0~ + c1~ y + c2~ y^2) ),  A = p_L^2/2, B = p_R^2/2, y = 2 B:
    T = (a x + b)/(c x + d), j = c x + d:  U~ = U j^9 and, with k = c/(pi i), c2~ = c2 j^5, c1~ = c1 j^3 + 4 c2 j^4 k, c0~ = c0 j + c1 j^2 k + 2 c2 j^3 k^2  (weight 1 of the right sum)."""
    T, U, (c0, c1, c2) = blocks(z, tau)
    x, c, d = T.copy(), np.zeros(T.shape), np.ones(T.shape)            # T = M x, M = (a b; c d); keep the row (c, d) of M
    for _ in range(60):
        n = np.round(x.real)
        x, d = x - n, d + 0 * n + c * n                                # T = M T^n x'  ->  (c, d) -> (c, c n + d)
        s = np.abs(x) < 1 - 1e-9
        if not s.any():
            break
        x = np.where(s, -1 / x, x)                                     # x = S x', S = (0 -1; 1 0):  (c, d) -> (d, -c)
        c, d = np.where(s, d, c), np.where(s, -c, d)
    j = c * x + d
    k = c / (1j * PI)
    return x, U * j**9, (c0 * j + c1 * j**2 * k + 2 * c2 * j**3 * k * k, c1 * j**3 + 4 * c2 * j**4 * k, c2 * j**5)


def a2(k, cap):
    n = max(9, int(np.ceil(np.sqrt(2 * cap / 3))) + 1)
    m = np.arange(-n, n + 1)
    a, b = (x.ravel() for x in np.meshgrid(m, m, indexing="ij"))
    x = a[:, None] * AL[0] + b[:, None] * AL[1] + k * WL
    e1 = AL[0] / np.sqrt(2)
    e2 = np.cross(np.ones(3) / np.sqrt(3), e1)
    y = x @ e1 + 1j * (x @ e2)
    return y[np.abs(y)**2 <= cap + 1e-9]


def series(name, cap=5):
    """{k: {norm: number}} of the left directions that do not mix, for the class k of the mixed plane."""
    m = [dict(zip(*np.unique(np.round(np.abs(a2(k, 2 * cap))**2, 4), return_counts=True), strict=True)) for k in (0, 1)]

    def mul(p, q):
        o = {}
        for a, x in p.items():
            for b, y in q.items():
                if a + b <= cap + 1e-6:
                    o[round(a + b, 4)] = o.get(round(a + b, 4), 0) + x * y
        return o

    def add(*t):
        o = {}
        for f, p in t:
            for a, x in p.items():
                o[a] = o.get(a, 0) + f * x
        return o
    t, c = m
    t2, c2 = mul(t, t), mul(c, c)
    e6 = [add((1, mul(t2, t)), (2, mul(c2, c))), add((3, mul(t, c2)))]
    e8_ = add((1, mul(e6[0], t)), (2, mul(e6[1], c)))
    if name == "size":                                                 # N = E8 + E8 + torus: the third plane of the point SU(9)^2 x U(1)^2 mixes with the right one
        return {(0, 0): mul(e8_, e8_), (1, 1): mul(e8_, e8_)}
    if name == "line":                                                 # a plane of the first E8 (E8 = E6 + A2) mixes with the right one: classes (left plane, right plane)
        return {(k, r): mul(mul(e6[k], e8_), (t, c)[r]) for k in (0, 1) for r in (0, 1)}
    if name == "nine":                                                 # from the point SU(3)^9: N = E6^3 + A2(-1) (tetracode); a plane of the first E6 = A2^3 mixes with the right one
        e0, e1 = e6
        e00, e01, e11 = mul(e0, e0), mul(e0, e1), mul(e1, e1)
        return {(0, 0): add((1, mul(t2, e00)), (2, mul(c2, e11))), (1, 0): add((1, mul(c2, e00)), (2, mul(mul(t, c), e11))),
                (0, 1): add((1, mul(t2, e11)), (2, mul(c2, e01))), (1, 1): add((1, mul(c2, e11)), (2, mul(mul(t, c), e01)))}
    raise ValueError(name)


def vectors(name, t, phase=0., cap=5):
    """{(A, B): number of vectors p of N} at the boost t from the point SU(9)^2 x U(1)^2 ("nine": from SU(3)^9), (p_L^2 + p_R^2)/2 <= cap."""
    ch, sh = np.cosh(t), np.sinh(t) * np.exp(1j * phase)
    big = 2 * cap * np.exp(2 * abs(t))
    out = {}
    for (k, r), other in series(name, 2 * cap).items():
        for s1 in ((1, -1) if k else (1,)):
            for s2 in ((1, -1) if r else (1,)):
                if name == "size" and s1 != s2:
                    continue
                x, y = s1 * a2(k, big), s2 * a2(r, big)
                X, Y = np.abs(ch * x[:, None] + sh * y[None])**2, np.abs(ch * y[None] + np.conj(sh) * x[:, None])**2
                ok = X + Y <= 2 * cap
                for a, b in zip(X[ok], Y[ok], strict=True):
                    for n, m in other.items():
                        if a + b + n <= 2 * cap + 1e-9:
                            q = (round((a + n) / 2, 8), round(b / 2, 8))
                            out[q] = out.get(q, 0) + m
    ab = np.array(list(out))
    return ab[:, 0], ab[:, 1], np.array(list(out.values()), float)


def cell(tau, start, nt=10, nr=14, nx=24, ny=10):
    """Points and weights of the unit cell without the disc |z| < start: the square |x|, |y| < 1/2 in polar form (upper half, F(z) = F(-z)) and the strip 1/2 < y < tau_2 - 1/2."""
    g, w = np.polynomial.legendre.leggauss(nt)
    c = np.arange(0, 5) * PI / 4
    z, ws = [], []
    gr, wr = np.polynomial.legendre.leggauss(nr)
    for a, b in itertools.pairwise(c):
        for t, wt in zip((a + b) / 2 + (b - a) / 2 * g, (b - a) / 2 * w, strict=True):
            R = .5 / max(abs(np.cos(t)), abs(np.sin(t)))
            u = (start**-2 + R**-2) / 2 + (start**-2 - R**-2) / 2 * gr                      # u = 1/r^2: r dr = du/(2 u^2)
            z += list(u**-.5 * np.exp(1j * t))
            ws += list(2 * wt * (start**-2 - R**-2) / 2 * wr / (2 * u * u))
    H = tau.imag - 1
    g, w = np.polynomial.legendre.leggauss(max(3, int(np.ceil(ny * min(H, 1.5)))))
    if H > 1e-9:
        for y, wy in zip(.5 + H / 2 * (g + 1), H / 2 * w, strict=True):
            z += list((np.arange(nx) + .5) / nx + 1j * y)
            ws += [wy / nx] * nx
    elif H < -1e-9:                                                    # tau_2 < 1: the square is too tall, use the hexagon instead
        return hexagon(tau, start, nt, nr)
    return np.array(z), np.array(ws)


def hexagon(tau, start, nt=12, nr=14):
    """The same for the cell of the points closest to 0, all in polar form."""
    near = np.array([1, tau, tau - 1, tau + 1, -1, -tau, 1 - tau, -tau - 1])
    f = np.linspace(0, PI, 20001)
    d = (np.abs(near) / 2 / np.maximum(np.cos(f[:, None] - np.angle(near)), 1e-9)).argmin(1)
    c = [0., *f[1:][np.diff(d) != 0], PI]
    g, w = np.polynomial.legendre.leggauss(nt)
    gr, wr = np.polynomial.legendre.leggauss(nr)
    z, ws = [], []
    for a, b in itertools.pairwise(c):
        for t, wt in zip((a + b) / 2 + (b - a) / 2 * g, (b - a) / 2 * w, strict=True):
            R = (np.abs(near) / 2 / np.maximum(np.cos(t - np.angle(near)), 1e-9)).min()
            u = (start**-2 + R**-2) / 2 + (start**-2 - R**-2) / 2 * gr
            z += list(u**-.5 * np.exp(1j * t))
            ws += list(2 * wt * (start**-2 - R**-2) / 2 * wr / (2 * u * u))
    return np.array(z), np.array(ws)


class Node:
    """Everything that does not depend on the point of the space, for one tau."""

    def __init__(self, tau, start=.2, nc=48, nr=7):
        self.tau, self.start, self.nc = tau, start, nc
        zs, ws = cell(tau, start)
        self.out = [(ws, reduced(zs + a * tau + b, tau)) for a in range(3) for b in range(3)]
        ph = np.exp(2j * PI * (np.arange(nc) + .5) / nc)
        self.ph = ph
        g, w = np.polynomial.legendre.leggauss(nr)
        r = start * (g + 1) / 2
        self.disc = ((start / 2 * w * r)[:, None] * np.full(nc, 2 * PI / nc)).ravel(), reduced((r[:, None] * ph).ravel(), tau)
        self.cusp = [reduced(start * ph + a * tau + b, tau) for a in range(3) for b in range(3) if a or b]

    @staticmethod
    def sum(q, A, B, m):
        x, U, co = q
        f = 0
        for i in range(0, len(A), 400):
            a, b, k = A[i:i + 400], B[i:i + 400], m[i:i + 400]
            f = f + (np.exp(2j * PI * x[:, None] * a) * np.conj(np.exp(2j * PI * x[:, None] * b) * sum(c[:, None] * (2 * b)**i for i, c in enumerate(co)))) @ k
        return U * f

    def value(self, A, B, m, split=False, wide=None):
        """tau_2 int d^2z F, by analytic continuation of the powers at z = 0.  wide: the vectors up to a higher shell (12 or more) for the images translated by tau and 2 tau, where
        large terms cancel (R2424)."""
        t = sum(w @ self.sum(q, *(wide if wide and i >= 3 else (A, B, m))) for i, (w, q) in enumerate(self.out))
        t = t + self.disc[0] @ self.sum(self.disc[1], A, B, m)
        z, n, near = self.start * self.ph, np.arange(self.nc), []
        for x, U, co in self.cusp:
            lq = 2j * PI * x - 3 * np.log(z)                      # the channel p of the loop is the vertex (1 - w) p, norm 3 p^2
            lq = lq.real + 1j * np.unwrap(lq.imag)
            rot = np.exp(-1j * PI * n / self.nc)                       # the first point is at half a step
            for a, b, k in zip(A, B, m, strict=True):
                if a + b > 3.2:
                    continue
                h = np.fft.fft(z**2 * U * np.exp(a * lq)) / self.nc * rot
                g = np.fft.fft(z**2 * sum(c * (2 * b)**j for j, c in enumerate(co)) * np.exp(b * lq)) / self.nc * rot
                d = round(3 * (a - b))                                 # 3 a + i = 3 b + l
                for i in range(16):
                    l = i + d
                    if 0 <= l < 16:
                        s = 3 * a + i
                        c = k * h[i] * np.conj(g[l]) * PI / self.start**2           # h, g carry start^i, start^l
                        c *= self.start**(3 * (a + b))
                        if abs(s - 1) < 1e-6:
                            near.append(c)
                        else:
                            t = t + c / (s - 1)
        return (self.tau.imag * t / self.tau.imag**3 / 3, near) if split else self.tau.imag * t / self.tau.imag**3 / 3


def grid(n=5, top=4., m=6):
    """Half of the fundamental domain: (tau, weight d^2 tau/tau_2^2)."""
    g, w = np.polynomial.legendre.leggauss(n)
    out = []
    for a, wa in zip((g + 1) / 4, w / 4, strict=True):
        lo = np.sqrt(1 - a * a)
        for b, wb in zip(lo + (1 - lo) * (g + 1) / 2, (1 - lo) / 2 * w, strict=True):
            out.append((complex(a, b), 2 * wa * wb / b**2))
    g, w = np.polynomial.legendre.leggauss(m)
    for b, wb in zip(1 + (top - 1) * (g + 1) / 2, (top - 1) / 2 * w, strict=True):
        out += [(complex(a, b), wb / 3 / b**2) for a in (1 / 12, 3 / 12, 5 / 12)]
    return out


def masses(points, top=3.4, n=5, m=7, start=.2, wide=None):
    """m^2 in the units of origin-18 at each point (A, B, m), and its tail above top, with the integrand falling as tau_2^-2 (exact for massless loops only)."""
    tot, last = np.zeros(len(points)), np.zeros(len(points))
    nd = grid(n, top, m)
    for i, (tau, w) in enumerate(nd):
        N = Node(tau, start)
        v = np.array([N.value(*p, wide=wide and wide[j]).real for j, p in enumerate(points)]) * FAC
        tot += w * v
        if i >= len(nd) - 3:
            last += v / 3
    t = last * nd[-1][0].imag**2 / 3 / top**3
    return tot + t, t


if __name__ == "__main__":
    if sys.argv[1:] == ["check"]:
        check()
        print("the two classes give the same coefficients, relative error", blocks.err)
    elif sys.argv[1:] == ["shells"]:                                   # six points of the two tables again, with shells up to 12 in the translated images
        c = PI / 3
        pts = [("size", .001, 0), ("size", 1.4, c), ("nine", 0., 0), ("nine", .05, 0), ("nine", .3, 0), ("nine", .8, 0)]
        a, b = (masses([vectors(*p) for p in pts], wide=x)[0] for x in (None, [vectors(*p, cap=12) for p in pts]))
        for p, x, y in zip(pts, a, b, strict=True):
            print(p[0], "boost", p[1], "phase", round(p[2], 3), "m^2, shells up to 5 and up to 12:", x.round(4), y.round(4), flush=True)
    elif sys.argv[1:2] in (["masses"], ["nine"]):
        c = PI / 3                                                     # "size": phase 0 goes to the square torus (t = .2747), 60 degrees opens the plane
        pts = [("size", .001, 0), ("size", .15, 0), ("size", .2747, 0)] + [("size", t, c / 2) for t in (.2, .4)] + [("size", t, c) for t in (.2, .4, .6, .8, 1., 1.2, 1.4)]
        pts += [("line", t, p) for p in (0, c / 2, c) for t in (.05, .2, .4, .6, .8, 1., 1.2)]
        if sys.argv[1] == "nine":
            pts = [("nine", 0., 0)] + [("nine", t, p) for p in (0, c / 2, c) for t in (.05, .1, .2, .3, .45, .6, .8, 1., 1.2)]
        a, b = masses([vectors(*p) for p in pts])
        for p, x, y in zip(pts, a, b, strict=True):
            print(p[0], "boost", p[1], "phase", round(p[2], 3), "m^2", x.round(3), "of it, tail", y.round(2), flush=True)
