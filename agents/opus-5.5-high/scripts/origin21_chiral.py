# ruff: noqa: E501, E741
r"""D = 8, half turn, strings that violate C: upper bound for the mean mass^2 of the scalars of the chiral factors, from modular invariance alone  (task origin-21).

C violation (origin-20): a characteristic vector of K = Z^(16,2) is Q_1 + .. + Q_d mod 2K, Q_i orthogonal purely left roots, d = 3 or 7.   K contains A1^d + K',
K' even of signature (16 - d, 2) with the discriminant form of A1^d;  w = sum m_i Q_i/2 + u,  class j = number of odd m_i,  u^2 = j/2 mod 2,  w^2 = j mod 2,
and the spinor coset K + c/2 has the same u with every m_i shifted by one.  So the string is a sum over u in K'* of functions of (j, u^2, u_R^2).
Target: sum over i of the masses^2 of the 2 real scalars J_(Q_i) psi:  insertion 16 pi^2 y^2 P x - 4 pi y (2 P + d x),  P = sum m_i^2/2,  x = u_R^2.
Constraints: Theta'_j(-1/tau) = W 2^(-d/2) sum_i K_j(i) Theta'_i(tau), W = (-i tau)^((16-d)/2) (i taubar)   (K_j: Krawtchouk polynomials).
No tachyon: x >= 1 if u^2 + j/2 <= 1 and u is not 0;  x >= 1/4 if u^2 = 0 (2 u is a null vector of K; u purely left would mean d = 3).
Run: python FILE d
"""
import sys
from math import comb

import numpy as np
from origin21_bound import MASS, NH, PI, corner, taus
from scipy.optimize import linprog
from scipy.special import expn


def kraw(d, j, i):
    return sum((-1)**l * comb(i, l) * comb(d - i, j - l) for l in range(j + 1))


def poly():
    M = NH
    t = [np.zeros(M) for _ in range(5)]                                # t3, t4, t2 (q^(1/8) out), and the two theta functions of A1: norms m^2/2, even m, odd m (1/2 out)
    for n in range(-9, 10):
        if n * n < M:
            t[0][n * n] += 1
            t[1][n * n] += (-1)**n
        if n * (n + 1) < M:
            t[2][n * (n + 1)] += 1
        if 2 * n * n < M:
            t[3][2 * n * n] += 1                                       # norm (2n)^2/2 = 2 n^2 -> q^(norm/2), index = norm
        if 2 * n * (n + 1) < M:
            t[4][2 * n * (n + 1)] += 1
    return t


def mul(a, b):
    return np.convolve(a, b)[:NH]


def power(a, n):
    r = np.zeros(NH)
    r[0] = 1
    for _ in range(n):
        r = mul(r, a)
    return r


class Chiral:
    def __init__(self, d, k=2, a=None, b=2, D=8, gap=.25):
        self.gap = gap
        self.d, self.k, self.b, self.s = d, k, b, (D + 2) / 2
        self.a = 16 - d if a is None else a
        t3, t4, t2, z0, z1 = poly()
        inv = np.zeros(NH)
        inv[0] = 1
        for n in range(1, NH):
            for j in range(2 * n, NH):
                inv[j] += inv[j - 2 * n]
        e12, e24 = power(inv, 12), power(inv, 24)
        V, O = mul((power(t3, 4) - power(t4, 4)) / 2, e12), mul((power(t3, 4) + power(t4, 4)) / 2, e12)
        S = np.zeros(NH)
        S[1:] = mul(power(t2, 4) / 2, e12)[:-1]
        le, lo, ls = (power(t3, k) + power(t4, k)) / 2, (power(t3, k) - power(t4, k)) / 2, power(t2, k)
        A = [mul(power(z1, j), power(z0, d - j)) for j in range(d + 1)]    # norm = j/2 + index
        B = [A[j] * (j / 2 + np.arange(NH)) for j in range(d + 1)]
        self.sec = []
        for j in range(d + 1):                                         # (left offset in q, left, left with P inserted, right, sign)
            x, y = (le, lo) if j % 2 == 0 else (lo, le)
            f = d - j
            self.sec.append([(-1 + j / 4, mul(mul(x, A[j]), e24), mul(mul(x, B[j]), e24), V, 1), (-1 + j / 4, mul(mul(y, A[j]), e24), mul(mul(y, B[j]), e24), O, 1),
                             (-1 + k / 8 + f / 4, mul(mul(ls, A[f]), e24), mul(mul(ls, B[f]), e24), S, -1)])
        self.t, self.w = np.array(corner()).T
        self.w, i = self.w.real, np.arange(NH)
        q = [np.exp(1j * PI * self.t)[:, None]**(i + 2 * off) for j in range(d + 1) for off, *_ in self.sec[j]]
        qr = np.conj(np.exp(1j * PI * self.t))[:, None]**(i - 1.)
        self.val = [[sum(sg * (q[3 * j + l] @ (L, LP)[m]) * (qr @ R) for l, (_, L, LP, R, sg) in enumerate(self.sec[j])) for m in (0, 1)] for j in range(d + 1)]

    def psi(self, j, n, x):
        """Rows (energy, mean mass^2 of the 2 d chiral directions, the same for the other 2 a directions) of the vector u of class j, norm n, u_R^2 = x."""
        s, d, b, a = self.s, self.d, self.b, self.a
        out = np.zeros((3, len(x)))
        big = lambda E: np.where(np.isfinite(E), E, 1e6)              # noqa: E731
        u2 = n + x                                                     # u_L^2

        def rows(e0, e1, e2, P):
            """P = sum m_i^2/2; e0, e1, e2 = integrals with 1, y, y^2."""
            lap = lambda p, r: np.where(p * x < 1e-12, 0, 16 * PI**2 * p * x * e2) - 4 * PI * (b * p + r * x) * e1   # noqa: E731
            return np.array([e0, lap(P, d) / (b * d), lap(u2, a) / (b * a)])
        for off, L, LP, R, sg in self.sec[j]:
            for l in np.flatnonzero(L):
                jr = 2 * (off + l / 2 + n / 2 + .5)
                if abs(jr - round(jr)) < 1e-9 and 0 <= round(jr) < NH and R[round(jr)]:
                    z = 4 * PI * (-.5 + round(jr) / 2 + x / 2)
                    if z.min() < -1e-9:                               # only the unit vectors without momentum (u = 0): analytic continuation; they do not feel the targets
                        assert LP[l] == 0 and x.max() < 1e-12
                        continue
                    z = np.maximum(z, 0)
                    with np.errstate(all="ignore"):
                        E = [big(expn(int(s) - m, z) if s - m >= 1 else np.exp(-z) / z) for m in range(3)]
                    out += sg * L[l] * R[round(jr)] * rows(*E, LP[l] / L[l])
        y = self.t.imag
        ex = np.exp(-2 * PI * np.outer(x, y)) * self.w * y**-s
        f, g = ((v * np.exp(1j * PI * self.t * n)).real for v in self.val[j])
        e = [ex @ (h * y**m) for h in (f, g) for m in range(3)]         # f: weight 1, g: weight P
        out[0] += e[0]
        out[1] += (16 * PI**2 * x * e[5] - 4 * PI * (b * e[4] + d * x * e[1])) / (b * d)
        out[2] += (16 * PI**2 * x * u2 * e[2] - 4 * PI * (b * u2 + a * x) * e[1]) / (b * a)
        return -.25 * MASS * out

    def points(self, top, dx=.02):
        out = []
        for j in range(self.d + 1):
            for m in range(-int(top), int(top)):
                n = j / 2 + 2 * m
                lo, hi = max(0., -n), (top - n) / 2
                if j == 4 and n == 0:
                    lo = self.gap                                      # 2 u is null and in K, so 4 x >= 1; x = 0 would mean d = 3
                if n + j / 2 <= 1 + 1e-9:
                    lo = max(lo, 1.)
                if hi > lo:
                    out.append((j, n, lo + (hi - lo) * np.linspace(0, 1, max(3, int((hi - lo) / dx)))**1.3))
        return out

    def functionals(self, j, n, x, T):
        ex = lambda t: np.exp(1j * PI * (t * n + 2j * t.imag * x))     # noqa: E731
        rows = []
        for t in T:
            r = np.sqrt((-1j * t)**(self.a / 2) * (1j * np.conj(t))**(self.b / 2))
            A, B = ex(-1 / t) / r, ex(t) * r * 2**(-self.d / 2)
            for i in range(self.d + 1):
                y = (i == j) * A - kraw(self.d, i, j) * B + 0j
                rows += [y.real, y.imag]
        return np.array(rows)


def solve(C, T, top=16., dx=.02, target=(1, 2), drop=1e-9, verbose=True, y0=None, extra=()):
    """Least upper bound of a mean of the targets (weights >= 0 with sum 1, chosen by the program); with y0: of the sum of exp(-pi y0 (u^2 + 2 u_R^2)) instead."""
    F, P, tag = [], [], []
    for j, n, x in [*C.points(top, dx), *extra]:
        F.append(C.functionals(j, n, x, T))
        P.append(C.psi(j, n, x)[list(target)] if y0 is None else np.exp(-PI * y0 * (n + 2 * x))[None])
        tag += [(j, n, y) for y in x]
    F, P = np.concatenate(F, 1), np.concatenate(P, 1)
    v, p0 = C.functionals(0, 0., np.zeros(1), T)[:, 0], C.psi(0, 0., np.zeros(1))[list(target), 0] if y0 is None else np.ones(1)
    wt = np.exp(PI * np.sqrt(3) / 2 * np.array([t[1] + 2 * t[2] for t in tag]))
    G = np.c_[F * wt, 10 * v]
    nr = np.linalg.norm(G, axis=1)
    k = nr > 1e-9 * nr.max()
    F, v, nr, G = F[k], v[k], nr[k], G[k] / nr[k][:, None]
    U, S, _ = np.linalg.svd(G, full_matrices=False)
    r = (S > drop * S[0]).sum()
    Q = (U[:, :r] / S[:r]).T / nr
    A, v2, m = Q @ F, Q @ v, len(p0)
    sc = np.maximum(np.abs(A).max(0), np.abs(P).max(0))
    R = linprog(np.r_[v2, p0], A_ub=(np.r_[A, P] / sc).T, b_ub=np.zeros(len(sc)), A_eq=[np.r_[np.zeros(r), np.ones(m)]], b_eq=[1], bounds=[(None, None)] * r + [(0, 1)] * m,
                method="highs", options={"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9})
    if R.status:
        print("   status", R.status, R.message)
        return None, None, None
    mu = -R.ineqlin.marginals / sc
    act = [(*(round(float(y), 3) for y in tag[i]), round(float(mu[i]), 2)) for i in np.flatnonzero(mu > 1e-6) if tag[i][1] + 2 * tag[i][2] < 5]
    if verbose:
        print("   functionals", r, "states", len(tag), "from u = 0:", p0.round(1), "weights", R.x[r:].round(4), flush=True)
    return R.fun, act, (Q.T @ R.x[:r], np.flatnonzero(k), R.x[r:])


def verify(C, T, sol, target=(1, 2), grids=((0., 26., .0031), (26., 70., .05), (70., 160., .5)), cut=26.):
    """On grids finer and longer than that of the program, N = u^2 + 2 u_R^2:  largest (targets + constraints) exp(0.8 pi N) for N <= 16 and exp(0.6 pi N) for N in 16-26, 26-70, 70-160;
    and the states with N <= cut where it is positive.  The bound moves by at most (first) sum exp(-0.8 pi N) + (largest of the others) sum exp(-0.6 pi N).
    Beyond 160 every term falls at least as exp(-pi N min(Im t, Im -1/t)), printed by the main program: faster than 0.6."""
    c, k, wt = sol
    worst, cuts = np.zeros(4), []
    for low, top, dx in grids:
        for j, n, x in C.points(top, dx):
            x = x[n + 2 * x >= low]
            if not len(x):
                continue
            e = n + 2 * x
            v = (c @ C.functionals(j, n, x, T)[k] + wt @ C.psi(j, n, x)[list(target)]) * np.exp(PI * .8 * e)
            np.maximum.at(worst, np.searchsorted([16, 26, 70], e), v * np.where(e > 16, np.exp(-PI * .2 * e), 1))
            w = np.r_[-np.inf, v, -np.inf]
            i = np.flatnonzero((v > 1e-6) & (e <= cut) & (w[1:-1] >= w[:-2]) & (w[1:-1] >= w[2:]))    # local maxima
            if len(i):
                cuts.append((j, n, x[i]))
    return worst, cuts


if __name__ == "__main__":
    d = int(sys.argv[1])
    C = Chiral(d)
    tg = [int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [1, 2]
    T = taus(4, 2)
    z8, z4 = (solve(C, T, y0=y, verbose=False)[0] for y in (.8, .6))
    print("d", d, "sum of exp(-pi y (u^2 + 2 u_R^2)) at y = 0.8 and 0.6 <=", round(z8, 2), round(z4, 2), flush=True)
    for n1, n2 in ((4, 2), (5, 2)):
        T, extra = taus(n1, n2), []
        print("points", n1, n2, "| least imaginary part of t and -1/t:", round(min(min(t.imag, (-1 / t).imag) for t in T), 3), flush=True)
        for step in range(8):
            b, act, sol = solve(C, T, target=tg, extra=extra)
            if b is None:
                break
            v, cuts = verify(C, T, sol, target=tg)
            total = b + v[0] * z8 + v[1:].max() * z4
            print("points", n1, n2, "round", step, "| bound on the grid", round(b, 3), "| violation for norms 0-16-26-70-160:", *(f"{x:.3g}" for x in v), "| corrected bound", round(total, 3), flush=True)
            if total - b < .05:
                break
            extra += cuts
        if b is not None:
            print("   states of the extremal solution (class, u^2, u_R^2, number):", act[:14], flush=True)
