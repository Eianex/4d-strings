# ruff: noqa: E501
"""One-loop forces of the a2cubed contents with a separate Standard Model (a2cubed-51): free masses and least number of chosen masses.

A chiral pair adds db * (2/3 F + 1/3 S): F = log(M_s / fermion mass), S = log(M_s / scalar mass), scalars never below the
superpartner scale m_S (a2cubed-two-loops). Masses from k vevs: eps^k / sqrt(alpha'), 1/sqrt(alpha') = g M_Pl / sqrt(32 pi)
= 2.31 M_s, with M_s the unification scale of the running. Data and conventions of a2cubed_rank_tests.py (712eb02b). String thresholds left out.
Run: python FILE CONTENT.json   with {"name": {"e": 11, ...}} or {"name": {"e": [k, ...], ...}} (orders: also the chosen masses)
"""

import json
import sys
from math import log, pi, sqrt

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

MZ = 91.19
INV = np.array([1 / 0.118, 127.95 * 0.2312, 127.95 * 0.7688])
SM, SUSY, K = np.array([-7, -19 / 6, 41 / 6]), np.array([4.0, 25 / 6, 25 / 6]), np.array([2, 2, 10 / 3])
DB = {"Q": (2, 3, 1 / 3), "u": (1, 0, 8 / 3), "d": (1, 0, 2 / 3), "L": (0, 1, 1), "e": (0, 0, 2), "W": (0, 2, 0), "8": (3, 0, 0)}
COLOUR = ("Q", "u", "d", "8")
UNIT = log(1.2209e19 / sqrt(32 * pi) / 5.27e17)  # log of (1/sqrt(alpha')) / M_s


def string_scale(x):
    return 5.27e17 * sqrt(4 * pi / x)


def reach(ms, m_s, floor):
    """Largest 2/3 F + 1/3 S."""
    return 2 / 3 * log(ms / floor) + 1 / 3 * log(ms / max(floor, m_s))


def free(content, m_s, colour=1e16, other=1e3, grid=None):
    """(miss, 1/alpha_st, {type: sum of the logs over its copies})."""
    best = (99.0, 0, {})
    t = [k for k in content if content[k]]
    for x in np.arange(5, 25.01, 0.05) if grid is None else grid:
        ms = string_scale(x)
        a = np.array([DB[k] for k in t], float).T / 2 / pi
        r = INV - K * x - SM * log(ms / MZ) / 2 / pi - SUSY * log(ms / m_s) / 2 / pi
        n = len(t)
        up = [content[k] * reach(ms, m_s, colour if k in COLOUR else other) for k in t]
        z = linprog(np.r_[np.zeros(n), 1], A_ub=np.r_[np.c_[a, -np.ones(3)], np.c_[-a, -np.ones(3)]], b_ub=np.r_[r, -r], bounds=[(0, u) for u in up] + [(0, None)], method="highs")
        if z.status == 0 and z.fun < best[0] - 1e-9:
            best = float(z.fun), float(x), dict(zip(t, np.round(z.x[:n], 1).tolist(), strict=True))
    return best


def chosen(orders, m_s, colour=1e16, other=1e3, goal=0.5, eps=(0.05, 0.5), grid=None, cap=None, exact=False):
    """Least number of copies with a mass put by hand; the rest eps^k / sqrt(alpha') (k = None: light, anywhere below eps^7).
    exact: S = min(F, log(ms / m_s)) with one more binary each; without it S is only bounded above (optimistic if "scalar slack" > 0)."""
    cp = [(t, k) for t, ks in orders.items() for k in ks]
    n, best = len(cp), None
    for x in np.arange(5.5, 25, 0.5) if grid is None else grid:
        ms = string_scale(x)
        r = INV - SM * log(ms / MZ) / 2 / pi - SUSY * log(ms / m_s) / 2 / pi
        # x, eps, miss, F_j, S_j, b_j ; contribution of a copy 2/3 F + 1/3 S, S = min(F, log(ms / m_s))
        nv = 3 + 3 * n + (n if exact else 0)
        a = np.zeros((3, nv))
        a[:, 0] = K
        cap_s = log(ms / m_s)
        for j, (t, _) in enumerate(cp):
            a[:, 3 + j] = 2 / 3 * np.array(DB[t]) / 2 / pi
            a[:, 3 + n + j] = 1 / 3 * np.array(DB[t]) / 2 / pi
        u, d = a.copy(), a.copy()
        u[:, 2], d[:, 2] = -1, 1
        rows, hi = [], []
        lo, top = np.zeros(nv), np.ones(nv)
        lo[:3], top[:3] = (x - 0.25, -log(eps[1]), 0), (x + 0.25, -log(eps[0]), goal if cap is None else 99)
        for j, (t, k) in enumerate(cp):
            f = log(ms / (colour if t in COLOUR else other))
            top[3 + j], top[3 + n + j] = f, min(f, cap_s)
            lo[3 + j] = lo[3 + n + j] = -UNIT
            v = np.zeros(nv)
            v[3 + n + j], v[3 + j] = 1, -1
            rows.append(v)
            hi.append(0)  # S <= F
            if k is None:
                v = np.zeros(nv)
                v[3 + j], v[1] = -1, 7
                rows.append(v)
                hi.append(UNIT)
                top[3 + 2 * n + j] = 0
                continue
            for g in (1, -1):
                v = np.zeros(nv)
                v[3 + j], v[1], v[3 + 2 * n + j] = g, -g * k, -60
                rows.append(v)
                hi.append(-g * UNIT)
            if j and cp[j - 1] == cp[j]:
                v = np.zeros(nv)
                v[2 + 2 * n + j], v[3 + 2 * n + j] = -1, 1
                rows.append(v)
                hi.append(0)
        # S = F when F <= cap_s: lower bound S >= F - (F_max - cap_s) is not exact; checked after the solution
        cons = [LinearConstraint(u, -np.inf, r), LinearConstraint(d, r, np.inf), LinearConstraint(np.array(rows), -np.inf, hi)]
        for j in range(n):
            if top[3 + j] <= cap_s:
                v = np.zeros(nv)
                v[3 + n + j], v[3 + j] = 1, -1
                cons.append(LinearConstraint(v[None], 0, 0))
            elif exact:
                for v0, hi0 in (({3 + j: 1, 3 + n + j: -1, 3 + 3 * n + j: -60}, 0), ({3 + n + j: -1, 3 + 3 * n + j: 60}, 60 - cap_s)):
                    v = np.zeros(nv)
                    v[list(v0)] = list(v0.values())
                    cons.append(LinearConstraint(v[None], -np.inf, hi0))
        c = np.zeros(nv)
        if cap is None:
            c[3 + 2 * n:3 + 3 * n], c[2] = 1, 1e-3
        else:
            c[2] = 1
            v = np.zeros(nv)
            v[3 + 2 * n:3 + 3 * n] = 1
            cons.append(LinearConstraint(v[None], 0, cap))
        z = milp(c, constraints=cons, integrality=np.r_[np.zeros(3 + 2 * n), np.ones(nv - 3 - 2 * n)], bounds=Bounds(lo, top), options={"time_limit": 20})
        if z.x is None:
            continue
        b = np.round(z.x[3 + 2 * n:3 + 3 * n])
        key = (int(b.sum()), float(z.x[2])) if cap is None else (float(z.x[2]), int(b.sum()))
        if best is None or key < best[0]:
            m = ms * np.exp(-z.x[3: 3 + n])
            bad = max((min(z.x[3 + j], cap_s) - z.x[3 + n + j] for j in range(n)), default=0)
            best = key, {"1/alpha_st": round(float(z.x[0]), 2), "eps": round(float(np.exp(-z.x[1])), 3), "miss": round(float(z.x[2]), 3),
                         "chosen": [f"{cp[j][0]}(k={cp[j][1]}) {m[j]:.1e}" for j in range(n) if b[j]],
                         "light": [f"{cp[j][0]} {m[j]:.1e}" for j in range(n) if cp[j][1] is None], "scalar slack": round(float(bad), 2)}
    return best


def main(path):
    for name, c in json.load(open(path, encoding="utf8")).items():
        od = {k: v for k, v in c.items() if isinstance(v, list)}
        n = {k: len(v) if isinstance(v, list) else v for k, v in c.items()}
        print("==", name, n, od)
        for m_s in (1e3, 1e4, 1e6, 1e8, 1e10, 1e12):
            print(f"  m_S {m_s:.0e}, every mass free, miss by colour floor:", {f"{c:.0e}": [round(v, 2) for v in free(n, m_s, c)[:2]] for c in (1e16, 1e14, 1e12, 1e11, 1e10, 1e8)}, flush=True)
        for m_s in (1e3, 1e10) if od else ():
            for col in (1e16, 1e11, 1e8):
                a, b = chosen(od, m_s, col, cap=0), chosen(od, m_s, col)
                print(f"  m_S {m_s:.0e} colour >= {col:.0e} | none chosen: {a and a[1]} | least: {b and b[0][0]} {b and b[1]}", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
