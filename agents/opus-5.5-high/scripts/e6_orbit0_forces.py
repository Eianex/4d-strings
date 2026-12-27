"""Orbit 0 (content of S): the three couplings with superpartners at a fixed scale (R6401-R6403).

1/alpha_i(M_s) = 1/alpha_i(M_Z) - b_i(SM) ln(M_susy/M_Z)/2pi - b_i(MSSM + 3 (5+5bar))
                 ln(M_s/M_susy)/2pi - sum_j n_j db_ij ln(M_s/M_j)/2pi   against   k_i x,
k = (2, 2, 10/3),
M_s = 5.27e17 GeV sqrt(4 pi / x); order (3, 2, Y) with Y(e^c) = 1. The miss is the largest of the
three differences; at one loop it is the same at every scale.
Method 1: linear programme in the logarithms at fixed x, x scanned and refined.
Method 2: plain grid in (x, M_x) with the running integrated numerically step by step.
Run: python FILE
"""

import json
from fractions import Fraction as Fr
from itertools import product
from math import exp, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import linprog, minimize_scalar

MZ = 91.19
INV = np.array([1 / .118, 127.95 * .2312, 127.95 * .7688])
K = np.array([2, 2, 10 / 3])
SM = np.array([-7, -19 / 6, 41 / 6])
MSSM = np.array([-3, 1, 11.])
UNIT = {"octet": (3, 0, 0), "triplet": (0, 2, 0), "e pair": (0, 0, 2), "5+5bar": (1, 1, Fr(5, 3)),
        "doublet pair": (0, 1, 1)}
UNIT = {k: np.array(v, float) for k, v in UNIT.items()}
S = {"octet": 2, "triplet": 2, "e pair": 2}
OUT = Path(__file__).resolve().parents[1] / "data" / "e6_orbit0_forces.json"


def ms(x):
    return 5.27e17 * sqrt(4 * pi / x)


def rest(x, susy, fives=3, inv=INV):
    """1/alpha_i(M_s) without the free extras, minus k_i x"""
    return (inv - SM * log(susy / MZ) / 2 / pi
            - (MSSM + fives * UNIT["5+5bar"]) * log(ms(x) / susy) / 2 / pi - K * x)


def best(groups, susy=2e3, fives=3, inv=INV, xs=(.6, 25.)):
    """(miss, x, masses): groups = list of db vectors, one free mass each in [susy, M_s]."""
    g = np.array(groups, float).reshape(-1, 3).T
    n = g.shape[1]

    def at(x):
        r, top = rest(x, susy, fives, inv), log(ms(x) / susy) / 2 / pi
        # last rows: the couplings run up from the data keep 1/alpha >= 1 at M_s
        s = linprog(np.eye(n + 1)[n], np.block([[g, -np.ones((3, 1))], [-g, -np.ones((3, 1))],
                                                [g, np.zeros((3, 1))]]),
                    np.r_[r, -r, r + K * x - 1], bounds=[(0, top)] * n + [(0, None)])
        return (s.x[n], s.x[:n]) if s.status == 0 else (99., np.zeros(n))
    grid = np.linspace(*xs, 245)
    x0 = grid[int(np.argmin([at(x)[0] for x in grid]))]
    m = minimize_scalar(lambda x: at(x)[0], bounds=(max(xs[0], x0 - .15), x0 + .15),
                        method="bounded", options={"xatol": 1e-7})
    miss, t = at(m.x)
    return miss, m.x, [ms(m.x) * exp(-2 * pi * u) for u in t]


def flow(x, masses, susy=2e3, fives=3, loops=1, inv=INV):
    """1/alpha at M_s by numerical integration. masses: [(db, mass, two-loop matrix)]"""
    def rhs(t, y):
        m = exp(t)
        b = SM.copy() if m < susy else MSSM + fives * UNIT["5+5bar"]
        two = SM2 if m < susy else MSSM2 + fives * TWO["5+5bar"]
        for db, mass, b2 in masses:
            if m > mass:
                b, two = b + db, two + b2
        return -b / 2 / pi - (two @ (1 / y) / 8 / pi**2 if loops == 2 else 0)
    knots = sorted({log(MZ), log(susy), log(ms(x)), *(log(m) for _, m, _ in masses)})
    y, low = inv.copy(), inv.min()
    for a, b in zip(knots, knots[1:], strict=False):
        s = solve_ivp(rhs, (a + 1e-12, b - 1e-12), y, rtol=1e-9, atol=1e-9, max_step=.5)
        y, low = s.y[:, -1], min(low, s.y.min())
    return y, low


# two-loop gauge terms, order (3, 2, Y): b_ij with alpha_j, no Yukawas
def two(fields, gauge):
    """chiral superfields (dim3, dim2, y, number): 4 T_i C_j terms, plus the vector part"""
    out = np.array(gauge, float)
    for d3, d2, y, n in fields:
        t3 = {1: 0, 3: .5, 8: 3}[d3]
        t2 = {1: 0, 2: .5, 3: 2}[d2]
        c = np.array([{1: 0, 3: 4 / 3, 8: 3}[d3], {1: 0, 2: .75, 3: 2}[d2], y * y])
        index = np.array([t3 * d2, t2 * d3, d3 * d2 * y * y])
        out += n * 4 * np.outer(index, c)
        out += n * np.diag([2 * 3 * index[0], 2 * 2 * index[1], 0])
    return out


SM2 = np.array([[-26, 4.5, 11 / 6], [12, 35 / 6, 1.5], [44 / 3, 4.5, 199 / 18]])
FAMILY = [(3, 2, 1 / 6, 1), (3, 1, 2 / 3, 1), (3, 1, 1 / 3, 1), (1, 2, .5, 1), (1, 1, 1, 1)]
MSSM2 = two([(a, b, y, 3) for a, b, y, _ in FAMILY] + [(1, 2, .5, 2)], np.diag([-54, -24, 0]))
TWO = {"octet": two([(8, 1, 0, 1)], np.zeros((3, 3))),
       "triplet": two([(1, 3, 0, 1)], np.zeros((3, 3))),
       "e pair": two([(1, 1, 1, 2)], np.zeros((3, 3))),
       "5+5bar": two([(3, 1, 1 / 3, 2), (1, 2, .5, 2)], np.zeros((3, 3)))}
assert np.allclose(MSSM2, [[14, 9, 11 / 3], [24, 25, 3], [88 / 3, 9, 199 / 9]])


def total(content):
    return sum((n * UNIT[k] for k, n in content.items()), np.zeros(3))


def predict(susy=2e3, content=S, extra=(0, 0, 0)):
    """alpha_3(M_Z) when x and one common mass fit alpha_2 and alpha_Y exactly"""
    db, lo, hi = total(content), .3, 25.

    def solve(x):
        r = rest(x, susy) - np.array(extra)
        return r, r[1] / db[1]                          # r_i = db_i t
    f = [(x, solve(x)[0][2] - db[2] * solve(x)[1]) for x in np.linspace(lo, hi, 4000)]
    out = []
    for (a, u), (b, v) in zip(f, f[1:], strict=False):
        if u * v <= 0:
            x = a - u * (b - a) / (v - u)
            r, t = solve(x)
            inv3 = INV[0] - (r[0] - db[0] * t)
            out.append((x, ms(x) * exp(-2 * pi * t), ms(x), inv3, 1 / inv3))
    return out


def grid(susy=2e3):
    """Method 2 for one common mass."""
    out = (9e9,)
    b = [(total({k: n}), TWO[k] * n) for k, n in S.items()]
    for x in np.arange(.6, 8, .2):
        for lm in np.arange(log(1e11), log(ms(x)), .4):
            y, low = flow(x, [(d, exp(lm), t) for d, t in b], susy)
            if low >= 1:
                out = min(out, (abs(y - K * x).max(), x, exp(lm)))
    return out


def two_loop(susy=2e3, max_iter=4000):
    from scipy.optimize import minimize
    b = [(total({k: n}), TWO[k] * n) for k, n in S.items()]

    def f(p):
        x, lm = p
        if not .6 < x < 25 or not log(susy) < lm < log(ms(x)):
            return 99.
        y, low = flow(x, [(d, exp(lm), t) for d, t in b], susy, loops=2)
        return abs(y - K * x).max() if low >= 1 else 99.
    s = min((minimize(f, (x, lm), method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-5})
             for x in (3., 6., 9.) for lm in (28., 33., 37.)), key=lambda s: s.fun)
    return s.fun, s.x[0], exp(s.x[1])


def main():
    out, types = {}, {k: total({k: n}) for k, n in S.items()}
    full = MSSM + 3 * UNIT["5+5bar"] + total(S)
    print("b(3, 2, Y) of S:", full, "GUT normalised b1:", full[2] * 3 / 5)
    x0 = best([], fives=3)
    print(f"0 free masses, octets, triplets, e pairs at M_s: miss {x0[0]:.2f} at x = {x0[1]:.2f}")
    tev = np.array([rest(x, 2e3) - total(S) * log(ms(x) / 2e3) / 2 / pi for x in (1, 5, 10)])
    print("0 free masses, everything at 2 TeV: 1/alpha(M_s) - k x at x = 1, 5, 10:", tev.round(1),
          "-> least miss", round(min(abs(rest(x, 2e3) - total(S) * log(ms(x) / 2e3) / 2 / pi).max()
                                     for x in np.arange(.05, 25, .01)), 2))
    out["zero"] = x0[:2]
    for susy in (1e3, 2e3, 1e4, 1e6):
        m = best([total(S)], susy)
        out[f"one mass, M_susy {susy:.0e}"] = m
        print(f"TEST A, M_susy = {susy:.0e}: miss {m[0]:.3f}, x = {m[1]:.2f}, M_x = {m[2][0]:.2e}, "
              f"M_s = {ms(m[1]):.2e}, 1/alpha(M_s) = {(K * m[1]).round(1)}")
        for p in predict(susy):
            print("    exact fit of alpha_2, alpha_Y: x, M_x, M_s, 1/alpha_3, alpha_3 =",
                  *(f"{q:.4g}" for q in p))
        d = rest(m[1], susy) - total(S) * log(ms(m[1]) / m[2][0]) / 2 / pi
        print("    data minus model (3, 2, Y):", d.round(2), " 1/alpha run up to M_s:",
              (d + K * m[1]).round(2), f" g_s = {sqrt(4 * pi / m[1]):.1f}")
    for g in (3, 2, 1.5, 1):
        m = best([total(S)], xs=(4 * pi / g**2, 40.))
        print(f"  with g_s <= {g}: miss {m[0]:.2f}, x = {m[1]:.2f}, M_x = {m[2][0]:.1e}")
        out[f"g_s <= {g}"] = m
    m = best([total(S)])
    y, low = flow(m[1], [(total({k: n}), m[2][0], TWO[k] * n) for k, n in S.items()])
    print(f"method 2 at the optimum of method 1: miss {abs(y - K * m[1]).max():.4f}, least 1/alpha "
          f"{low:.2f}; grid:", *(f"{q:.4g}" for q in grid()))
    print("two loops, no Yukawas: miss, x, M_x =", *(f"{q:.4g}" for q in two_loop()))
    print("5+5bar also at M_s (forbidden while supersymmetric):", best([total(S)], fives=0))
    for a, b in ((("octet",), ("triplet", "e pair")), (("triplet",), ("octet", "e pair")),
                 (("e pair",), ("octet", "triplet"))):
        m = best([sum(types[k] for k in a), sum(types[k] for k in b)])
        print("two free masses", a, b, f"miss {m[0]:.4f}, x = {m[1]:.2f}",
              [f"{q:.1e}" for q in m[2]])
    m = best(list(types.values()))
    print(f"three free masses: miss {m[0]:.4f}", [f"{q:.1e}" for q in m[2]])
    hits, seen = [], 0
    for n in product(range(5), repeat=4):
        if not any(n):
            continue
        seen += 1
        c = dict(zip(("octet", "triplet", "e pair", "doublet pair"), n, strict=True))
        if best([total(c)], xs=(.6, 14))[0] <= 2:
            hits.append(n)
    print(f"control: {len(hits)} of {seen} invented contents pass test A")
    out["control"] = [len(hits), seen]
    OUT.write_text(json.dumps(out, default=float) + "\n")


if __name__ == "__main__":
    main()
