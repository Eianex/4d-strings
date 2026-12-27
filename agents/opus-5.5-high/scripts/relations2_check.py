# ruff: noqa: E501
r"""Independent check of E1, E2, R1 and R2 of relations.md (task relations-2).  Imports nothing from relations_*.py.

1  coefficients of E1 and E2 from weights: every multiplet is written as weights of colour, weak isospin and Y, and its index is summed weight by weight, gauginos included
2  number of families n and of colours c apart (hypercharges 1/2c, -(1/2 + 1/2c), 1/2 - 1/2c, -1/2, 1), by exact fractions with random family charges
3  discrete charges: flux through S2 x S2, whole numbers, differences of index between two backgrounds of equal length (levels 5/3 : 1 : 1) = E1 (mixed) and 2 (A2 - A3) (weak)
4  R1 and R2 against a direct integration from the string scale to p: NSVZ equation for the three couplings, one-loop anomalous dimensions, every heavy pair taken off at its own physical mass
   (its holomorphic mass over the square root of its wave functions), random pairs of all seven kinds.  This tests signs, powers and the constants 10, 4 and the powers of g2^2, g3^2.
Run: python FILE [OUT.json]
"""

import itertools
import json
import sys
from fractions import Fraction as F
from math import log, pi
from random import Random

import numpy as np
from scipy.integrate import solve_ivp


# 1, 2 ------------------------------------------------------------------------------------------------
def rep(c):
    """{kind: list of (colour weight index vector as {i: coefficient} or root, weak T3, Y)} through the three indices of one component sum: (T colour, T weak, sum Y^2), computed from weights."""
    col = [[F(int(i == j)) - F(1, c) for j in range(c)] for i in range(c)]                       # weights of the fundamental as diagonal generators
    zero, h = [F(0)] * c, F(1, 2)
    rho = (F(1), F(-1), *[F(0)] * (c - 2))                                                       # one coroot: sum over the weights of (w.rho)^2 = 2 (2T)
    dot = lambda w: sum(a * b for a, b in zip(w, rho, strict=True))  # noqa: E731
    neg = lambda w: [-a for a in w]  # noqa: E731
    roots = [[a - b for a, b in zip(col[i], col[j], strict=True)] for i, j in itertools.permutations(range(c), 2)] + [zero] * (c - 1)
    k = {"Q": [(w, s, F(1, 2 * c)) for w in col for s in (h, -h)], "u": [(neg(w), F(0), -h - F(1, 2 * c)) for w in col], "d": [(neg(w), F(0), h - F(1, 2 * c)) for w in col],
         "L": [(zero, s, -h) for s in (h, -h)], "e": [(zero, F(0), F(1))], "Hu": [(zero, s, h) for s in (h, -h)], "8": [(r, F(0), F(0)) for r in roots], "W": [(zero, F(s), F(0)) for s in (1, 0, -1)]}
    return {n: (sum(dot(w) ** 2 for w, _, _ in v) / 4, sum((2 * s) ** 2 for _, s, _ in v) / 4, sum(y * y for *_, y in v)) for n, v in k.items()}


def draw(rnd, n, c):
    """Left minus right side of E1 and E2 written with n and c, against the anomalies."""
    x = lambda: F(rnd.randint(-60, 60), 6)  # noqa: E731
    t, hu, hd = x(), x(), x()
    s = {k: [x() for _ in range(n)] for k in "QudLe"}
    fields = [(k, v) for k, z in s.items() for v in z] + [("Hu", hu), ("Hu", hd)]
    ep = {}
    for k in ("Q", "u", "d", "L", "e", "8", "W"):
        ep[k] = F(0)
        for _ in range(rnd.randint(0, 2)):
            a, b = x(), x()
            if k in "8W":
                fields.append((k, a))
                ep[k] += 2 * a - t
            else:
                fields += [(k, a), (k, b)]
                ep[k] += a + b - t
    r = rep(c)
    a3, a2, ay = (sum(r[k][i] * (v - t / 2) for k, v in fields) for i in range(3))
    a3, a2 = a3 + c * t / 2, a2 + 2 * t / 2
    S = {k: sum(v) for k, v in s.items()}
    mu = hu + hd
    du, dd, de = S["Q"] + S["u"] + n * (hu - t), S["Q"] + S["d"] + n * (hd - t), S["L"] + S["e"] + n * (hd - t)
    kappa = F((c + 1) ** 2, 2 * c)                                                               # (k2 + kY)/k3 for which the up quarks drop out; 8/3 at c = 3
    e1 = mu - F((c + 1) ** 2, 4) * t - (dd - de + ep["Q"] + ep["d"] - ep["L"] - ep["e"] - ep["W"] + F((c + 1) ** 2, 4) * ep["8"])
    e2 = c * S["Q"] + S["L"] - (du + dd - (n + 1) * mu + (c + F((c + 1) * n - 2, 2)) * t)
    e2 -= -((c - 2) * ep["Q"] - ep["u"] - ep["d"] + ep["L"] - c * ep["8"] + 2 * ep["W"])
    return a2 + ay - kappa * a3 - e1, 2 * (a2 - a3) - e2


# 3 ---------------------------------------------------------------------------------------------------
def background(v, x, n):
    """Zero modes weighted with the fermion charges: x = {kind: list of superfield charges}, gauginos and theta with charge qt."""
    col, weak = v[:3], v[3:]
    w = {"Q": [a + b for a in col for b in weak], "u": [a + b for a, b in itertools.combinations(col, 2)], "e": [sum(weak)], "d": [-a for a in col], "L": [-b for b in weak], "Hu": list(weak), "Hd": [-b for b in weak]}
    s = sum(sum(z * z for z in w[k]) * (q - x["qt"]) for k in w for q in x[k])
    return (s + x["qt"] * sum((a - b) ** 2 for g in (col, weak) for a, b in itertools.permutations(g, 2))) % n


def discrete(rnd):
    """For random charges in Z_N the two background differences are E1 and E2 as whole numbers mod N."""
    n = rnd.randint(2, 40)
    r = lambda k: [rnd.randrange(n) for _ in range(k)]  # noqa: E731
    x = {"Q": r(3), "u": r(3), "d": r(3), "L": r(3), "e": r(3), "Hu": r(1), "Hd": r(1), "qt": rnd.randrange(n)}
    s = {k: sum(v) for k, v in x.items() if k != "qt"}
    t, c = 2 * x["qt"], background((1, -1, 0, 0, 0), x, n)
    e1 = s["Hu"] + s["Hd"] - 4 * t - (s["Q"] + s["d"]) + (s["L"] + s["e"])
    e2 = 3 * s["Q"] + s["L"] + s["Hu"] + s["Hd"] - 5 * t - (2 * s["Q"] + s["u"] + s["d"] - 3 * t)
    return (background((0, 0, 1, -1, 0), x, n) - c - e1) % n, (background((0, 0, 0, 1, -1), x, n) - c - 2 * e2) % n


# 4 ---------------------------------------------------------------------------------------------------
KINDS = {"Q": (F(1, 6), 2, 3), "u": (F(2, 3), 1, 3), "d": (F(1, 3), 1, 3), "L": (F(1, 2), 2, 1), "e": (F(1), 1, 1), "8": (F(0), 1, 8), "W": (F(0), 3, 1)}


def number(k):
    """(sum Y^2, T weak, T colour), (Y^2, C weak, C colour) of one field."""
    y, d2, d3 = KINDS[k]
    t2, t3 = {1: 0, 2: 0.5, 3: 2}[d2], {1: 0, 3: 0.5, 8: 3}[d3]
    return np.array([float(y * y) * d2 * d3, t2 * d3, t3 * d2]), np.array([float(y * y), {1: 0, 2: 0.75, 3: 2}[d2], {1: 0, 3: 4 / 3, 8: 3}[d3]])


def direct(rng):
    """(R1 miss, R2 miss, sizes) for random holomorphic data at L = 1, units 8 pi^2 for 1/g^2, down to p <= mu."""
    names = ["Q0", "Q1", "Q2", "u0", "u1", "u2", "d0", "d1", "d2", "L0", "L1", "L2", "e0", "e1", "e2", "Hu", "Hd"]
    kind = [n[0] if n[0] != "H" else "L" for n in names]
    pairs = []
    for k in KINDS:
        for _ in range(rng.integers(0, 2)):
            pairs.append((k, float(rng.uniform(-12, -1))))                                         # ln of the holomorphic mass
    T = np.array([number(k)[0] for k in kind])
    C = np.array([number(k)[1] for k in kind])
    PT, PC = [number(k)[0] * (1 if k in "8W" else 2) for k, _ in pairs], [number(k)[1] for k, _ in pairs]
    y = rng.uniform(0.05, 0.6, 9)                                                                 # diagonal Yukawas at L: up, down, lepton
    lm, lk = float(rng.uniform(-16, -14)), rng.uniform(-3, 0, 3)                                  # ln mu, ln of three entries of QQQL that use every family
    f = 8 * pi**2 / 0.55 * np.array([5 / 3, 1, 1])                                                # f = 8 pi^2/g^2 + C ln g^2 at L
    CA = np.array([0, 2.0, 3.0])
    con = np.array([0, 2.0, 3.0])

    def coupling(r):
        """8 pi^2/g^2 from 8 pi^2/g^2 + C ln g^2 = r."""
        z = np.array(r, float)
        for _ in range(60):
            z = z - (z + con * np.log(8 * pi**2 / z) - r) / (1 - con / z)
        return z

    def gammas(g2, lz):
        g = (C @ (g2 * np.array([1, 1, 1]))) * -4 / (16 * pi**2)                                    # - d ln Z / d ln p, gauge part; Y^2 g'^2 enters like C g^2
        Y = np.exp(np.log(y) - 0.5 * np.array([lz[i % 3 + (0 if i < 6 else 9)] + lz[[3, 6, 12][i // 3] + i % 3] + lz[15 if i < 3 else 16] for i in range(9)])) ** 2 / (16 * pi**2)
        for i in range(3):
            g[i] += 2 * (Y[i] + Y[3 + i])
            g[3 + i] += 4 * Y[i]
            g[6 + i] += 4 * Y[3 + i]
            g[9 + i] += 2 * Y[6 + i]
            g[12 + i] += 4 * Y[6 + i]
        g[15] += 6 * Y[:3].sum()
        g[16] += 6 * Y[3:6].sum() + 2 * Y[6:9].sum()
        return g

    # state: r_a = 8 pi^2/g^2 + C ln g^2, ln Z of light fields, ln Z of each heavy pair (both fields together)
    live = list(range(len(pairs)))

    def rhs(_, s):
        g2 = 8 * pi**2 / coupling(s[:3])
        gl = gammas(g2, s[3:20])
        dr = 3 * CA - T.sum(0) + T.T @ gl
        dz = np.zeros(len(pairs))
        for i in live:
            gp = -4 * float(PC[i] @ g2) / (16 * pi**2)
            dr = dr - PT[i] + PT[i] * gp
            dz[i] = -2 * gp
        return np.r_[dr, -gl, dz]

    s, p = np.r_[f, np.zeros(17 + len(pairs))], 0.0
    phys = lambda s, i: pairs[i][1] - 0.5 * s[20 + i]  # noqa: E731
    stops = {"mu": lambda s: lm - 0.5 * (s[18] + s[19])}
    while True:
        ev = [lambda q, z, i=i: q - phys(z, i) for i in live] + [lambda q, z: q - stops["mu"](z)]
        for e in ev:
            e.terminal, e.direction = True, -1
        r = solve_ivp(rhs, (p, -40), s, events=ev, rtol=1e-11, atol=1e-12)
        p, s = r.t[-1], r.y[:, -1]
        hit = next(j for j, z in enumerate(r.t_events) if len(z))
        if hit == len(live):
            break
        live.pop(hit)
    # p = mu, some pairs may still be light: they are left out of the draw
    if live:
        return None
    g2 = 8 * pi**2 / coupling(s[:3])
    lz = s[3:20]
    ly = np.log(y) - 0.5 * np.array([lz[i % 3 + (0 if i < 6 else 9)] + lz[[3, 6, 12][i // 3] + i % 3] + lz[15 if i < 3 else 16] for i in range(9)])
    du, dd, de = ly[:3].sum(), ly[3:6].sum(), ly[6:].sum()
    K = lk.sum() - 0.5 * (3 * lz[:3].sum() + lz[9:12].sum())
    a = 4 * pi / g2
    c1, c2 = {"Q": -1, "u": 0, "d": -1, "L": 1, "e": 1, "8": -4, "W": 1}, {"Q": 1, "u": -1, "d": -1, "L": 1, "e": 0, "8": -3, "W": 2}
    j1 = lm + np.log(y[6:]).sum() - np.log(y[3:6]).sum() + sum(c1[k] * m for k, m in pairs)
    j2 = lk.sum() + 4 * lm - np.log(y[:6]).sum() + sum(c2[k] * m for k, m in pairs)
    left1 = pi * (a[0] + a[1] - 8 / 3 * a[2]) + log(g2[1]) - 4 * log(g2[2])
    left2 = 2 * pi * (a[1] - a[2]) + 2 * log(g2[1]) - 3 * log(g2[2])
    # at the unification point the three f are in the ratio 5/3 : 1 : 1 and cancel in both combinations
    right1, right2 = -9 * p + de - dd - j1, K - du - dd - j2
    return left1 - right1, left2 - right2, abs(right1), abs(right2), p, len(pairs)


def main(out=None):
    rnd, res = Random(5), {}
    for n, c in itertools.product(range(1, 7), (3, 5, 7)):
        for _ in range(20):
            assert draw(rnd, n, c) == (0, 0), (n, c)
    print("1, 2: E1 and E2 are the anomaly differences, exact, for 1 to 6 families and 3, 5, 7 colours")
    for _ in range(500):
        assert discrete(rnd) == (0, 0)
    print("3: the same with whole numbers modulo N, 500 draws of N and charges")
    rng, rows = np.random.default_rng(4), []
    while len(rows) < 25:
        r = direct(rng)
        if r:
            rows.append(r)
    m = np.array(rows)
    res = {"R1, R2: largest miss": np.abs(m[:, :2]).max(0).tolist(), "size of the right side": m[:, 2:4].max(0).tolist(), "pairs": [int(m[:, 5].min()), int(m[:, 5].max())], "draws": len(m)}
    print("4:", res)
    if out:
        json.dump(res, open(out, "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
