# ruff: noqa: E501, E741
r"""Upper bound for the sum of all the masses^2 of a lattice space, from modular invariance alone  (task origin-21).

String without supersymmetry with h of order 2 in dimension D: L = Z^k + K, K odd unimodular of signature (a, b) = (26 - D - k, 10 - D), all a b directions flat at tree level.
Lap V = sum over w in K of psi_(w^2)(w_R^2) + the same over the characteristic coset K + c/2.   The theta functions of K obey for every tau
    Theta(-1/tau) = W Theta(tau),   Theta_s(tau) W = Theta_-(-1/tau),   W = (-i tau)^(a/2) (i taubar)^(b/2),   Theta_- = sum (-1)^(w^2).
Dual linear program: numbers c_j with  psi + sum_j c_j C_j <= 0  on every vector allowed without tachyons;  then  Lap V <= sum_j c_j C_j(w = 0) = B,  for every lattice and plane.
B < 0 proves (up to the grid and the double precision) that one mass^2 is negative everywhere.
Run: python FILE D k [a b]
"""
import sys

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import linprog
from scipy.special import expn

PI = np.pi
NH = 40                                                                # powers of q^(1/2)
MASS = 3 / (2 * PI**2)


def sectors(k):
    """[(left coefficients, right coefficients)] for even, odd and spinor vectors of K; left from q^-1 (times q^(k/8) for the spinors), right from q^(-1/2)."""
    M = NH
    t3, t4, t2 = np.zeros(M), np.zeros(M), np.zeros(M)
    for n in range(-9, 10):
        if n * n < M:
            t3[n * n] += 1
            t4[n * n] += (-1)**n
        if n * (n + 1) < M:
            t2[n * (n + 1)] += 1
    mul = lambda a, b: np.convolve(a, b)[:M]                          # noqa: E731

    def p(a, n):
        r = np.zeros(M)
        r[0] = 1
        for _ in range(n):
            r = mul(r, a)
        return r
    inv = np.zeros(M)
    inv[0] = 1
    for n in range(1, M):
        for j in range(2 * n, M):
            inv[j] += inv[j - 2 * n]
    e12, e24 = p(inv, 12), p(inv, 24)
    V, O = mul((p(t3, 4) - p(t4, 4)) / 2, e12), mul((p(t3, 4) + p(t4, 4)) / 2, e12)
    s = np.zeros(M)
    s[1:] = mul(p(t2, 4) / 2, e12)[:-1]
    le, lo = mul((p(t3, k) + p(t4, k)) / 2, e24), mul((p(t3, k) - p(t4, k)) / 2, e24)
    return {"e": [(le, V), (lo, O)], "o": [(lo, V), (le, O)], "s": [(-mul(p(t2, k), e24), s)]}


def corner(n=14):
    g, w = leggauss(n)
    out = []
    for u, wu in zip((g + 1) / 4, w / 4, strict=True):
        lo = np.sqrt(1 - u * u)
        out += [(complex(u, lo + (1 - lo) * (x + 1) / 2), 2 * wu * wb * (1 - lo) / 2) for x, wb in zip(g, w, strict=True)]
    return out


class Case:
    def __init__(self, D, k, a=None, b=None):
        self.D, self.k = D, k
        self.a, self.b = (26 - D - k if a is None else a), (10 - D if b is None else b)
        self.s = (D + 2) / 2
        self.sec = sectors(k)
        self.nodes = corner()

    def psi(self, kind, n, x):
        """(phi, Laplacian of phi) of one vector of norm n at w_R^2 = x."""
        s, k = self.s, self.k
        sh = k / 8 if kind == "s" else 0.
        A, B = 16 * PI**2 * (n + x) * x, -4 * PI * (self.b * (n + x) + self.a * x)
        out = np.zeros((2, len(x)))
        i = np.arange(NH)
        for L, R in self.sec[kind]:
            for j in np.flatnonzero(L):
                jr = 2 * (-1 + sh + j / 2 + n / 2 + .5)
                if abs(jr - round(jr)) < 1e-9 and 0 <= round(jr) < NH and R[round(jr)]:
                    z = np.maximum(4 * PI * (-.5 + round(jr) / 2 + x / 2), 0)
                    c = L[j] * R[round(jr)]
                    with np.errstate(all="ignore"):
                        E = [expn(int(s) - m, z) if s - m >= 1 else np.exp(-z) / z for m in range(3)]   # int_1 y^(m - s) e^(-z y)
                    AE = np.where(np.abs(A) < 1e-12, 0, A * np.where(np.isfinite(E[2]), E[2], 1e6))
                    out += c * np.array([E[0], AE + B * np.where(np.isfinite(E[1]), E[1], 1e6)])
        for t, w in self.nodes:
            q = np.exp(1j * PI * t)
            f = sum((L @ q**(i - 2. + 2 * sh)) * (R @ np.conj(q)**(i - 1.)) for L, R in self.sec[kind]) * q**n
            v = w * t.imag**-s * f.real * np.exp(-2 * PI * t.imag * x)
            out += np.array([v, v * (A * t.imag**2 + B * t.imag)])
        return -.25 * out

    def low(self, kind, n):
        """Least w_R^2 without tachyon; None if absent."""
        lo = max(0., -n)
        if kind != "s" and (n == 1 or n == 0 and self.k):
            lo = 1.
        return lo

    def points(self, top, dx=.02):
        """[(kind, n, x grid)], n + 2 x <= top."""
        out = []
        s0 = (self.a - self.b) / 4 % 2
        for kind, ns in (("w", range(-int(top), int(top) + 1)), ("s", s0 + 2 * np.arange(-int(top), int(top)))):
            for n in ns:
                lo, hi = self.low(kind, n), (top - n) / 2
                if hi > lo:
                    out.append((kind, float(n), lo + (hi - lo) * np.linspace(0, 1, max(3, int((hi - lo) / dx)))**1.3))
        return out

    def functionals(self, kind, n, x, taus):
        """Rows: Re and Im of C1 and C2 at the points."""
        a, b = self.a, self.b
        ex = lambda t: np.exp(1j * PI * (t * n + 2j * t.imag * x))     # noqa: E731
        rows = []
        for t in taus:
            u = -1 / t
            W = (-1j * t)**(a / 2) * (1j * np.conj(t))**(b / 2)
            r = np.sqrt(W)
            sg = (-1)**round(n) if kind == "w" else 0
            if kind == "w":
                c = [ex(u) / r - ex(t) * r, sg * ex(u) / r, sg * ex(t) / 1 * r]
            else:
                c = [0 * x, -ex(t) * r, -ex(u) / r]                    # Theta_s(u) W(u) = Theta_-(t), W(u) = 1/W(t)
            for y in c:
                y = y + 0j
                rows += [y.real, y.imag]
        return np.array(rows)


def taus(n1=6, n2=3, h=.12):
    """Points of the fundamental domain next to its arc, angle from 60 to 90 degrees."""
    out = []
    for th in np.linspace(PI / 3, PI / 2, n1):
        for j in range(n2):
            out.append((1 + h * (j + .15)) * np.exp(1j * th))
    return out


def bound(C, top=16., n1=6, n2=3, h=.12, dx=.02, obj=1, extra=None, verbose=True):
    T = taus(n1, n2, h)
    pts = C.points(top, dx)
    F, P, tag = [], [], []
    for kind, n, x in pts:
        kd = "s" if kind == "s" else "e" if round(n) % 2 == 0 else "o"
        p = C.psi(kd, n, x)
        F.append(C.functionals(kind, n, x, T))
        P.append(p[obj] if extra is None else extra @ p)
        tag += [(kind, n, y) for y in x]
    F, P = np.concatenate(F, 1), np.concatenate(P)
    v = C.functionals("w", 0., np.zeros(1), T)[:, 0]
    keep = np.abs(np.c_[F, v]).max(1) > 1e-12
    F, v = F[keep], v[keep]
    # orthogonal combinations of the functionals, weighted
    wt = np.exp(PI * np.sqrt(3) / 2 * np.array([t[1] + 2 * t[2] for t in tag]))
    G = np.c_[F * wt, 10 * v]
    G /= np.linalg.norm(G, axis=1)[:, None]
    nr = np.linalg.norm(np.c_[F * wt, 10 * v], axis=1)
    U, S, _ = np.linalg.svd(G, full_matrices=False)
    r = (S > 1e-9 * S[0]).sum()
    Q = (U[:, :r] / S[:r]).T / nr
    A, v2 = Q @ F, Q @ v
    sc = np.maximum(np.abs(A).max(0), np.abs(P))
    R = linprog(v2, A_ub=(A / sc).T, b_ub=-P / sc, bounds=[(None, None)] * r, method="highs", options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9})
    if verbose:
        print("   functionals", r, "states", len(tag), R.message[:60], "bound", None if R.fun is None else R.fun, flush=True)
    act = []
    if R.status == 0:
        m = -R.ineqlin.marginals / sc
        act = [(tag[i], m[i]) for i in np.flatnonzero(m > 1e-6)]
    return R, act, (Q, T, keep)


if __name__ == "__main__":
    D, k = int(sys.argv[1]), int(sys.argv[2])
    C = Case(D, k, *[int(x) for x in sys.argv[3:5]])
    for n1, n2 in ((3, 1), (4, 2), (6, 2), (6, 3), (8, 3)):
        R, act, _ = bound(C, n1=n1, n2=n2)
        if R.status == 0:
            print(D, k, (C.a, C.b), "points", n1, n2, "largest sum of masses^2 <=", round(R.fun * MASS, 1), [(t[0], t[1], round(t[2], 3), round(m, 2)) for t, m in act][:14], flush=True)
