# ruff: noqa: E501, E741
r"""What the integers of E1 and E2 imply for the forces before any mass is chosen (task relations-3, question 4).

Each vector-like pair shifts the slopes (b3, b2, bY) by whole numbers or simple fractions; the two combinations that do not see the string coupling (levels 2, 2, 10/3) are
    F1 = 1/alpha_2 + 1/alpha_Y - (8/3)/alpha_3        slope of a pair  -2 k,   k = n_Q + n_d + 4 n_8 - n_L - n_e - n_W
    F2 = 1/alpha_2 - 1/alpha_3                        slope of a pair   l,     l = n_Q - n_u - n_d + n_L - 3 n_8 + 2 n_W
the same k and l that enter E1 and E2 for pairs with mass from K:  mu = (4 - k) t,  3 (3 Q + L) = (8 + l) t - 4 mu.
check   k, l from the slopes of each kind; the classes for given (k, l) mod 3 and the operators allowed, by listing Z_9 (t = 3) and Z_4, Z_8 (t = N/2)
table   for each light set with neutral mu: least number of other pairs, each of mass between LOW and 1 string scale, that closes the three forces exactly (linear programme in the logarithms; string scale
        5.27e17 GeV sqrt(4 pi/x), superpartners and the light set at m_S)
Run: python FILE OUT.json
"""

import itertools
import json
import sys
from fractions import Fraction as Fr
from math import log, pi, sqrt

import numpy as np
from scipy.optimize import linprog

KIND = {"Q": (3, 2, Fr(1, 6)), "u": (3, 1, Fr(-2, 3)), "d": (3, 1, Fr(1, 3)), "L": (1, 2, Fr(-1, 2)), "e": (1, 1, Fr(1)), "8": (8, 1, Fr(0)), "W": (1, 3, Fr(0))}
K1 = {"Q": 1, "u": 0, "d": 1, "L": -1, "e": -1, "8": 4, "W": -1}
L1 = {"Q": 1, "u": -1, "d": -1, "L": 1, "e": 0, "8": -3, "W": 2}
INDEX = {1: Fr(0), 2: Fr(1, 2), 3: Fr(1, 2), 8: Fr(3)}
WEAK = {1: Fr(0), 2: Fr(1, 2), 3: Fr(2)}
MZ, INV = 91.1876, np.array([1 / 0.1180, 29.59, 59.01 * 5 / 3])               # 1/alpha of colour, weak, hypercharge at M_Z (arXiv numbers of relations_rg.py)
SM, SUSY, LEVEL = np.array([-7, -19 / 6, 41 / 6]), np.array([4, 25 / 6, 25 / 6]), np.array([2, 2, 10 / 3])


def slope(k):
    """(b3, b2, bY) of a pair (one real field for 8 and W)."""
    c, w, y = KIND[k]
    n = 1 if k in "8W" else 2
    return tuple(n * z for z in (INDEX[c] * w, WEAK[w] * c, y * y * c * w))


def check():
    for k in KIND:
        b = slope(k)
        assert b[1] + b[2] - Fr(8, 3) * b[0] == -2 * K1[k] and b[1] - b[0] == L1[k], k


def classes(n, t, k, l):
    """All solutions with one class per kind, Q = 0 (hypercharge), LLHuHu in W: (order of the group they span, operators in W, dimension 6 from K)."""
    out = set()
    for L in range(n):
        for hu in range(n):
            mu = (4 - k) * t % n
            hd = (mu - hu) % n
            if (2 * L + 2 * hu - t) % n or (3 * L - (8 + l) * t + 4 * mu) % n:
                continue
            u, d, e = (t - hu) % n, (t - hd) % n, (t - L - hd) % n
            op = {"QQQL": L, "uude": 2 * u + d + e, "udd": u + 2 * d, "QdL": d + L, "LHu": L + hu}
            order = n // int(np.gcd.reduce([n, L, hu, hd, t]))
            out.add((order, tuple(k for k, v in op.items() if (v - t) % n == 0), tuple(k for k, v in {"QQu*e*": -u - e, "QLu*d*": L - u - d}.items() if v % n == 0)))
    return sorted(out)


def least(light, low, ms=(1e3, 1e4), kinds="QudLe8W"):
    """(least number of heavy pairs that closes the forces, the mix, x, m_S), None if none does."""
    b = {k: np.array([float(z) for z in slope(k)]) / 2 / pi for k in KIND}
    lt = sum((n * b[k] for k, n in light.items()), np.zeros(3))
    best = None
    for x0 in np.arange(1, 14.01, 0.25):
        big = 5.27e17 * sqrt(4 * pi / x0)
        r = INV - SM * log(big / MZ) / 2 / pi
        a = np.c_[np.array([b[k] for k in kinds]).T * log(1 / low), SUSY / 2 / pi + lt, LEVEL]
        s = linprog(np.r_[np.ones(len(kinds)), 0, 0], A_eq=a, b_eq=r, bounds=[(0, None)] * len(kinds) + [(log(big / ms[1]), log(big / ms[0])), (x0 - 0.125, x0 + 0.125)], method="highs")
        if s.status == 0 and (best is None or s.fun < best[0] - 1e-9):
            best = round(float(s.fun), 2), {k: round(float(v), 2) for k, v in zip(kinds, s.x, strict=False) if v > 1e-6}, round(float(s.x[-1]), 2), float(f"{big * np.exp(-s.x[-2]):.1e}")
    return best


def target(ms=3e3):
    """(k, l) that a light set at m_S should have so that no other pair is needed, at the string scale of its own coupling: real numbers."""
    out = []
    for x in (6, 8, 10, 12):
        big = 5.27e17 * sqrt(4 * pi / x)
        a = INV - SM * log(big / MZ) / 2 / pi - SUSY * log(big / ms) / 2 / pi
        t = log(big / ms) / 2 / pi
        out.append((x, round((8 / 3 * a[0] - a[1] - a[2]) / 2 / t, 2), round((a[1] - a[0]) / t, 2)))
    return out


def main(out):
    check()
    res = {"target (x, k, l)": target(), "classes": {}, "table": []}
    print("target", res["target (x, k, l)"])
    for name, n, t, ks in (("t of order 3", 9, 3, (0, 1)), ("t of order 2", 8, 4, (0, 1)), ("t of order 4", 16, 4, (0,))):
        per = 3 if n == 9 else 2 if t == 4 and n == 8 else 4
        for k in range(per) if n != 9 else ks:
            for l in range(per):
                z = classes(n, t, k, l)
                res["classes"][f"{name}, k = {k}, l = {l} mod {per}"] = z
                print(name, "k, l mod", per, (k, l), "mu", "from K" if (4 - k) * t % n == 0 else "in W" if (3 - k) * t % n == 0 else "in neither", z)
    for m in range(5):
        for s in itertools.combinations_with_replacement("QudLe8W", m):
            light = {k: s.count(k) for k in sorted(set(s))}
            k, l = sum(K1[z] for z in s), sum(L1[z] for z in s)
            row = {"light": light, "k": k, "l": l, "neutral mu for t of order": [o for o in (2, 3, 4) if (k - 4) % o == 0], "least": {str(low): least(light, low) for low in (0.1, 0.01)}}
            res["table"].append(row)
    for r in sorted((r for r in res["table"] if sum(r["light"].values()) <= 2 and r["neutral mu for t of order"]), key=lambda r: r["least"]["0.01"][0] if r["least"]["0.01"] else 999):
        print(r["light"], (r["k"], r["l"]), r["neutral mu for t of order"], r["least"])
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
