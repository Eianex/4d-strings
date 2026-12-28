# ruff: noqa: E501, E741
r"""One-loop mass of the twisted scalars of the D = 8, order 3 string at ANY point of its nine-dimensional space  (task origin-19, point 2).

Twisted scalars (243, by the Heisenberg group of translations they have one common mass at every point).  On the torus with two twist fields the momentum of the lattice N (signature (18, 2))
runs with a new modulus T(z), the period of the triple cover:
    F(z) = (1/3) sum_{a,b mod 3} G(z + a tau + b),   G = U(z) sum_{p in N} q_T^{p_L^2/2} conj( q_T^{p_R^2/2} (al + be p_R^2) ).
U, al, be do not know the point of the space.  They follow from the letters at SU(9)^2 x U(1)^2, where N = E8 + E8 + (A2 + A2(-1)); then the point SU(3)^9 is a prediction (control).
T: c(T)/a(T) = Theta_{A2+1}(z p)/Theta_{A2}(z p), a and c the cubic theta functions.
Run: python FILE check
"""
import itertools
import sys

import e6_vacuum_energy as ve
import numpy as np
from nosusy_z3_masses import plane, theta1
from nosusy_z3_model import AL, WL
from origin18_masses import A8, Golay, func, right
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
        out.append(((q * c).sum(-1), (q * c * u).sum(-1)))
    return out


def modulus(s):
    """T from s = c(T)/a(T) (c with 3 q^(1/3) + ...), modulo Gamma(3)."""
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
    return best, np.abs(ratio(best) - s)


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
    """At the points z (not reduced): T, U = [Theta_A2(z rho)/Theta_A2(T)]^9 / (theta_1(z)/theta_1')^2 / eta^24, and al, be of the right side (before the conjugation, divided by the same theta_1^2 and eta^12)."""
    z = np.asarray(z, complex).ravel()
    pl = plane(AL, WL, z[:, None] * RHO, tau, Z3, Z3)
    T, err = modulus(pl[1] / pl[0])
    assert err.max() < 1e-5, err.max()
    th = thetas(T)
    R = right((1, 1, -1), z, tau)
    r = [sum(R[tuple((x + j) % 3 for x in (0, k, 2 * k))] for j in range(3)) for k in (0, 1)]
    det = th[0][0] * th[1][1] - th[1][0] * th[0][1]
    t2 = theta1(z, tau)**2
    e = complex(np.asarray(ve.eta(tau)).ravel()[0])
    al, be = (r[0] * th[1][1] - r[1] * th[0][1]) / det, (r[1] * th[0][0] - r[0] * th[1][0]) / det
    return T, (pl[0] / th[0][0])**9 / t2 / e**24, al / t2 / e**12, be / t2 / e**12


def thetas(T):
    """[(Theta_k, sum x^2 q^(x^2/2))] of the classes k = 0, 1 of A2, also for small Im T."""
    T = np.asarray(T, complex)
    n = np.round(T.real)
    T, w = T - n, np.exp(2j * PI * n / 3)
    lo = T.imag < .6
    c = np.array(cubic(np.where(lo, -1 / T, T)))                       # (class, insertion, points)
    out = c.copy()
    f = 1j / T                                                         # Theta_k(T) = (i/T) S Theta(-1/T);  sum x^2 q^(x^2/2) = Theta'/(pi i)
    v0, v1 = np.tensordot(S3, c[:, 0], 1), np.tensordot(S3, c[:, 1], 1)
    out[:, 0] = np.where(lo, f * v0, c[:, 0])
    out[:, 1] = np.where(lo, f * (v1 / T**2) - f * v0 / T / (1j * PI), c[:, 1])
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
                T, U, al, be = blocks(z + a * tau + b, tau)
                th = thetas(T)
                rr = [np.conj(al * th[k][0] + be * th[k][1]) for k in (0, 1)]
                L = (su39 if S.name == "SU(3)^9" else su99)(th)
                N = L[0] * rr[0] + 2 * L[1] * rr[1]
                tot = tot + U * N / tau.imag**3 / 3
        print(S.name, "F from the letters", F.round(6), "ratio", (tot / F).round(8))


def reduced(z, tau):
    """x = T moved to the fundamental domain, and U~, al~, be~ with  G = U~ sum_p q_x^A conj( q_x^B (al~ + 2 B be~) ),  A = p_L^2/2, B = p_R^2/2:
    T = (a x + b)/(c x + d), j = c x + d:  U~ = U j^9,  be~ = be j^3,  al~ = al j - i be j^2 c/pi  (weights (9, 1) and (9, 3) of the lattice sums)."""
    T, U, al, be = blocks(z, tau)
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
    return x, U * j**9, al * j - 1j * be * j**2 * c / PI, be * j**3


def a2(k, cap):
    m = np.arange(-9, 10)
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
    raise ValueError(name)


def vectors(name, t, phase=0., cap=5):
    """{(A, B): number of vectors p of N} at the boost t from the point SU(9)^2 x U(1)^2, (p_L^2 + p_R^2)/2 <= cap."""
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
        x, U, al, be = q
        f = 0
        for i in range(0, len(A), 400):
            a, b, k = A[i:i + 400], B[i:i + 400], m[i:i + 400]
            f = f + (np.exp(2j * PI * x[:, None] * a) * np.conj(np.exp(2j * PI * x[:, None] * b) * (al[:, None] + 2 * b * be[:, None]))) @ k
        return U * f

    def value(self, A, B, m, split=False):
        """tau_2 int d^2z F, by analytic continuation of the powers at z = 0."""
        t = sum(w @ self.sum(q, A, B, m) for w, q in self.out)
        t = t + self.disc[0] @ self.sum(self.disc[1], A, B, m)
        z, n, near = self.start * self.ph, np.arange(self.nc), []
        for x, U, al, be in self.cusp:
            lq = 2j * PI * x - 3 * np.log(z)                      # the channel p of the loop is the vertex (1 - w) p, norm 3 p^2
            lq = lq.real + 1j * np.unwrap(lq.imag)
            rot = np.exp(-1j * PI * n / self.nc)                       # the first point is at half a step
            for a, b, k in zip(A, B, m, strict=True):
                if a + b > 3.2:
                    continue
                h = np.fft.fft(z**2 * U * np.exp(a * lq)) / self.nc * rot
                g = np.fft.fft(z**2 * (al + 2 * b * be) * np.exp(b * lq)) / self.nc * rot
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


if __name__ == "__main__":
    if sys.argv[1:] == ["check"]:
        check()
