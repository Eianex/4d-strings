# ruff: noqa: E501
"""One-loop forces with natural masses, then with the least number of chosen masses (protected-two, point 3).

k = (2, 2, 10/3), inputs of a2cubed_rank_tests.py. A copy whose lowest mass term has k vevs weighs min(M_s, U eps^k), U = 1.22e18 g_st GeV, M_s = 5.27e17 g_st GeV, one eps for all vevs.
Fermions of a pair count 2/3 of db from M, scalars 1/3 from max(M, m_S). Chosen copies: M free between the floor and M_s; their sum for each type is an interval, so the best choice is one linear programme.
Floors: d, u 1e16 GeV (1e4 if `light` is given, only when the symmetry forbids the exchange), Q, 8 and L types 2.5e3 and 1e3.
Run: python FILE OUT.json [light] NAME=d:1,1;L:2;Q:3;u:1;e:1;W:2 ...      (99 = no mass term known: such a copy is always a chosen one)
"""

import itertools
import json
import sys
from math import log, pi, sqrt

import numpy as np
from scipy.optimize import linprog

MZ, INV = 91.19, np.array([1 / 0.118, 127.95 * 0.2312, 127.95 * 0.7688])
SM, SUSY, K = np.array([-7, -19 / 6, 41 / 6]), np.array([4.0, 25 / 6, 25 / 6]), np.array([2, 2, 10 / 3])
DB = {"d": (1, 0, 2 / 3), "L": (0, 1, 1), "Q": (2, 3, 1 / 3), "e": (0, 0, 2), "u": (1, 0, 8 / 3), "W": (0, 2, 0), "8": (3, 0, 0)}
DB = {k: np.array(v, float) for k, v in DB.items()}
EPS = (0.02, 0.03, 0.05, 0.07, 0.1, 0.13, 0.16, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5)


def log_of(m, ms, m_s):
    """Coefficient of db: 2/3 log(M_s/M) + 1/3 log(M_s/max(M, m_S))."""
    return (2 * log(ms / m) + log(ms / max(m, m_s))) / 3


def best(copies, m_s, light, most=4, goal=0.5):
    floor = {"d": 1e4 if light else 1e16, "u": 1e4 if light else 1e16, "Q": 2.5e3, "8": 2.5e3, "L": 1e3, "e": 1e3, "W": 1e3}
    must = [c for c in copies if c[1] == 99]
    rest = [c for c in copies if c[1] != 99]
    out = []
    for n in range(most + 1):
        if len(must) > n:
            continue
        top = None
        for ch in sorted(set(itertools.combinations(rest, n - len(must)))):
            left = list(rest)
            for c in ch:
                left.remove(c)
            free = {}
            for t, _ in (*must, *ch):
                free[t] = free.get(t, 0) + 1
            for eps in EPS:
                for x0 in np.arange(5.5, 25, 1.0):
                    g = sqrt(4 * pi / x0)
                    ms, u = 5.27e17 * g, 1.22e18 * g
                    r = INV - SM * log(ms / MZ) / 2 / pi - SUSY * log(ms / m_s) / 2 / pi
                    r = r - sum((DB[t] / 2 / pi * log_of(min(ms, u * eps**k), ms, m_s) for t, k in left), np.zeros(3))
                    a = np.array([*(DB[t] / 2 / pi for t in free), K]).T
                    z = linprog(np.r_[np.zeros(len(free) + 1), 1], np.vstack([np.c_[a, -np.ones(3)], np.c_[-a, -np.ones(3)]]), np.r_[r, -r],
                                bounds=[*((0, c * log_of(floor[t], ms, m_s)) for t, c in free.items()), (x0 - 0.5, x0 + 0.5), (0, None)], method="highs")
                    if z.status == 0 and (top is None or z.x[-1] < top["miss"] - 1e-6):
                        top = {"miss": round(float(z.x[-1]), 3), "1/alpha_st": round(float(z.x[-2]), 2), "eps": eps, "chosen": [f"{t} (k={k})" for t, k in (*must, *ch)],
                               "sum of logs": {t: round(float(v), 1) for t, v in zip(free, z.x, strict=False)}}
            if top and top["miss"] < 1e-3:
                break
        out.append({"copies": n, **(top or {})})
        if top and top["miss"] <= goal:
            break
    return out


def main(out, *a):
    light = a[0] == "light"
    res = {}
    for s in a[light:]:
        name, o = s.split("=")
        copies = [(t.split(":")[0], int(k)) for t in o.split(";") for k in t.split(":")[1].split(",")]
        res[name] = {"orders": o, "light coloured pairs allowed": light}
        for m_s in (1e3, 1e6, 1e9, 1e12):
            res[name][f"{m_s:.0e}"] = v = best(copies, m_s, light)
            print(name, f"m_S {m_s:.0e}", *v, sep="\n    ", flush=True)
    json.dump(res, open(out, "w", encoding="utf8", newline="\n"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
