# ruff: noqa: E501, E741
r"""D = 8, one right plane, turn of ANY order: does modular invariance force a tachyon?  (task origin-19, point 3)

Group of the turn: Z_M, generator with phase e(1/M) on the right spinors, so angle 2/M on the right plane (odd M: a turn of order M; even M: it contains (-1)^F).
Pairs (c, d) that generate Z_M turn the plane on one of the two cycles: no right momentum, and the trace is f_v(tau) conj r_v(tau), v = (c, d)/M,
    r_v = k_v^4 / k_2v   (k = Klein forms: weight -1, k_v | g = k_{v g} exactly),   f_v holomorphic, weight -3, f_v | g = f_{v g}.
Light right levels of sector c (|c| <= M/2): NS ground state -|c|/M.  Unknowns: multiplicities m_c(E, x) >= 0 of the left states of level E <= 0 and turn phase x (c x = E mod 1).
Tachyon: a left level E < 0 with the same E and phase as a right NS state.
Constraints: for every h of weight 5 on Gamma(M) (products of five weight 1 Eisenstein series) the sum over pairs of f_v h_v has weight 2 and level 1, so no constant term.
The lattice is not used at all: only holomorphy, one left vacuum and positive multiplicities.   Run: python FILE [M ...]
"""
import itertools
import sys
from math import gcd

import numpy as np
from scipy.optimize import linprog


def e(x):
    return np.exp(2j * np.pi * x)


class Series:
    """Truncated series in q^(1/M), exponents 0..n-1."""

    @staticmethod
    def mul(a, b):
        n = len(a)
        return np.convolve(a, b)[:n]


def eis(a, b, M, n):
    """Weight 1 Eisenstein series of v = (a, b)/M, coefficients of q^(k/M), k < n:  e_v = (1/2 pi i) d/dz log(theta_1) + v1."""
    a, b = a % M, b % M
    s = np.zeros(n, complex)
    w = e(b / M)
    if a == 0:
        s[0] = .5 * (1 + w) / (w - 1)
    else:
        s[0] = a / M - .5
    for m in range(0, n // M + 2):                                    # - sum q^(m + a/M) w / (1 - q^(m + a/M) w) + sum q^(m - a/M) w^-1 / (1 - ...)
        for sg, ex, ph in ((-1, m * M + a, w), (1, m * M - a, 1 / w)):
            if ex <= 0:
                continue
            for j in range(1, (n - 1) // ex + 1):
                s[j * ex] += sg * ph**j
    return s


def eps(v, b):
    return (-1.)**(b[0] * b[1] + b[0] + b[1]) * e((b[1] * v[0] - b[0] * v[1]) / 2)


def klein(v, tau):
    """Klein form by its product, any real v."""
    q, z = e(tau), v[0] * tau + v[1]
    u = e(z)
    p = e(v[1] * (v[0] - 1) / 2) * e(tau * v[0] * (v[0] - 1) / 2) * (1 - u)
    for m in range(1, 60):
        p = p * (1 - q**m * u) * (1 - q**m / u) / (1 - q**m)**2
    return p


def right(c, d, M, n):
    """r_v as (lowest exponent times M^2-free offset, coefficients of q^(k/M)): levels E = -|c|/M + k/M for 0 <= c < M, up to 0."""
    c, d = c % M, d % M
    # phases by comparison with the products at a high point; series from the characters of the twisted plane
    A, B = c / M, d / M
    w = e(B)
    a2 = 2 * c
    s = np.zeros(n + 2 * M, complex)
    s[0] = 1

    def fac(ex, ph, power):                                           # (1 - q^(ex/M) ph)^power
        nonlocal s
        if ex == 0:
            s = s * (1 - ph)**power
            return
        for _ in range(abs(power)):
            t = np.zeros(len(s), complex)
            if power > 0:
                t[0] = 1
                if ex < len(t):
                    t[ex] = -ph
            else:
                for j in range(0, (len(t) - 1) // ex + 1):
                    t[j * ex] = ph**j
            s = Series.mul(s, t)
    for m in range(0, n // M + 3):
        fac(m * M + c, w, 4)
        if m:
            fac(m * M - c, 1 / w, 4)
            for _ in range(6):
                fac(m * M, 1, -1)
    # k_2v with 2 v1 = a2 / M in [0, 2): write it with v1 mod 1
    sh = a2 // M
    a3 = a2 - sh * M
    w2 = e(2 * B)
    for m in range(0, n // M + 3):
        fac(m * M + a3, w2, -1)
        if m:
            fac(m * M - a3, 1 / w2, -1)
    v2 = (a3 / M, 2 * B)
    lead4 = 4 * A * (A - 1) / 2
    lead2 = v2[0] * (v2[0] - 1) / 2
    ph = e(4 * B * (A - 1) / 2) / (e(v2[1] * (v2[0] - 1) / 2) * eps(v2, (sh, 0)))
    return lead4 - lead2, s[:n] * ph


def pairs(M):
    return [(c, d) for c in range(M) for d in range(M) if gcd(gcd(c, d), M) == 1]


def setup(M, seed=0, extra=12):
    """Unknowns, vacuum column and the linear constraints."""
    n = M + 1
    P = pairs(M)
    unk, col, lead, tach = [], {}, {}, {}
    for c in range(M // 2 + 1):                                       # sectors c and -c are conjugate: f_-v = - f_v
        ds = [d for d in range(M) if gcd(gcd(c, d), M) == 1]
        for d in ds:
            E0, s = right(c, d, M, n)
            assert abs(E0 + c / M) < 1e-9
            # F = f conj(r) = sum of m e(d y / M): y = turn phase of the left state relative to the right NS ground state.  c = 0: the vacuum against 16 sin^4 = r Z
            lead[c, d] = np.conj(s[0]) if c else 1 / np.conj(-2j * np.sin(2 * np.pi * d / M))
        lev = set()
        if c and 2 * c < M:                                           # right NS levels below 0: the ground state and the modes 2c/M, 1 - 2c/M of the plane
            for i, j in itertools.product(range(M + 1), repeat=2):
                E = -c + i * 2 * c + j * (M - 2 * c)
                if E < 0:
                    lev.add((E, (2 * i - 2 * j) % M))
        elif c:
            lev = {(-c, 0)}
        tach[c] = lev
        for E in (range(-M, 1) if c else (-M, 0)):
            for y in range(M):
                if (c * y - E - c) % M or (c == 0 and E == -M and y):
                    continue
                if gcd(c, M) == 1 and y != ((E + c) * pow(c, -1, M)) % M:
                    continue
                unk.append((c, E, y))
    for c, d in P:
        cc, dd, sg = (c, d, 1) if 2 * c <= M else (M - c, (-d) % M, -1)
        col[c, d] = [(k, E, sg * e(dd * y / M) / lead[cc, dd]) for k, (c1, E, y) in enumerate(unk) if c1 == cc]
    # constraints
    vs = [(a, b) for a in range(M) for b in range(M) if (a, b) != (0, 0)]
    cache = {v: eis(*v, M, n) for v in vs}
    gam = {}
    for c, d in P:                                                    # one matrix of SL2(Z/M) for each bottom row
        gam[c, d] = next((a, b) for a in range(M) for b in range(M) if (a * d - b * c) % M == 1)
    rng = np.random.default_rng(seed)
    rows = []
    rank = 0
    for t in range(4000):
        pick = [vs[i] for i in rng.integers(len(vs), size=5)]
        row = np.zeros(len(unk), complex)
        for c, d in P:
            a, b = gam[c, d]
            H = np.zeros(n, complex)
            for s in range(M):                                        # all matrices with this bottom row: (a, b) + s (c, d)
                p = None
                for x, y in pick:
                    f = cache[(x * (a + s * c) + y * c) % M, (x * (b + s * d) + y * d) % M]
                    p = f if p is None else Series.mul(p, f)
                H += p
            for k, E, z in col[c, d]:
                row[k] += z * H[-E]
        rows += [row.real, row.imag]
        if t % 6 == 5:
            A = np.array(rows)
            sv = np.linalg.svd(A / np.abs(A).max(), compute_uv=False)
            r2 = int((sv > 1e-9).sum())
            if r2 == rank and t > extra:
                break
            rank = r2
    A = np.array(rows)
    u, s, vt = np.linalg.svd(A / np.abs(A).max(), full_matrices=False)
    return unk, tach, vt[:rank], s


def solve(M, verbose=True):
    unk, tach, A, s = setup(M)
    vac = unk.index((0, -M, 0))
    phys = [k for k, (c, E, x) in enumerate(unk) if (E, x) in tach[c]]
    bounds = [(0, None)] * len(unk)
    bounds[vac] = (1, 1)
    cost = np.zeros(len(unk))
    cost[phys] = 1
    R = linprog(cost, A_eq=A, b_eq=np.zeros(len(A)), bounds=bounds, method="highs")
    if verbose:
        print("M", M, "unknowns", len(unk), "relations", len(A), "sv", s[len(A) - 1], s[len(A):len(A) + 1], "| least number of tachyonic levels:", R.fun if R.status == 0 else R.message, flush=True)
        if R.status == 0:
            print("    ", {k: round(float(v), 3) for k, v in zip(unk, R.x, strict=True) if v > 1e-7 and k[1] < 0}, "massless", {k: round(float(v), 2) for k, v in zip(unk, R.x, strict=True) if v > 1e-7 and k[1] == 0})
    return R, unk, tach, A


if __name__ == "__main__":
    # control of the covariance used
    g = (2, 1, 3, 2)
    t = .13 + .9j
    for v in ((.25, .125), (1 / 3, 2 / 3), (0, .2)):
        gt = (g[0] * t + g[1]) / (g[2] * t + g[3])
        vg = (v[0] * g[0] + v[1] * g[2], v[0] * g[1] + v[1] * g[3])
        assert abs(klein(v, gt) * (g[2] * t + g[3]) / klein(vg, t) - 1) < 1e-9
        b = (1, 1)
        assert abs(klein((v[0] + 1, v[1] + 1), t) / klein(v, t) / eps(v, b) - 1) < 1e-9
    for M, c, d in ((4, 1, 1), (4, 2, 1), (8, 3, 5), (12, 5, 1), (3, 2, 1), (9, 5, 2)):
        E, s = right(c, d, M, 6 * M)
        T = .1 + 1.2j
        val = klein((c / M, d / M), T)**4 / klein((2 * c / M, 2 * d / M), T)
        assert abs(sum(x * e(T * (E + k / M)) for k, x in enumerate(s)) / val - 1) < 1e-6, (M, c, d)
    for M in [int(x) for x in sys.argv[1:]] or (3, 4, 5, 6, 8, 9, 12):
        solve(M)
