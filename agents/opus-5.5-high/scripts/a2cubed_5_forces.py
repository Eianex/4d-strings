# ruff: noqa: E501
"""One-loop forces of content 5, copy by copy, with superpartners at a given scale (a2cubed-5).

Data as in a2cubed_rank_tests.py. A pair of mass m counts its fermions (2/3) from m and its scalars (1/3) from
max(m, m_S). Natural masses are eps^k / sqrt(alpha'), at most M_s. V is linear in the vevs (k = 1); V:0 puts it at M_s as in a2cubed-rank.
The least number of copies with a chosen mass is searched: all choices, linear programs in the logarithms, eps on a grid.
Run: python FILE OUT NAME=d:1,1,2;L:1,1;Q:1,2,3;e:1;V:1[@2e11,2e12] ...
"""

import itertools
import json
import sys
from math import exp, log, pi, sqrt

import numpy as np
from scipy.optimize import linprog

MZ = 91.19
INV = np.array([1 / 0.118, 127.95 * 0.2312, 127.95 * 0.7688])
SM = np.array([-7, -19 / 6, 41 / 6])
SUSY = np.array([4.0, 25 / 6, 25 / 6])
K = np.array([2, 2, 10 / 3])
DB = {"d": np.array([1, 0, 2 / 3]), "L": np.array([0, 1, 1.0]), "Q": np.array([2, 3, 1 / 3]),
      "e": np.array([0, 0, 2.0]), "u": np.array([1, 0, 8 / 3]),
      "V": np.array([0, 0, -4.0])}  # V: massive vector multiplet with the charge of e^c, eaten e pair included
FLOOR = {"d": 1e16, "u": 1e16, "Q": 2.5e3, "L": 1e3, "e": 1e3, "V": 1e13}
UNIT = 1.215e18 / 5.27e17
EPS = [0.05, 0.07, 0.1, 0.13, 0.16, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5]


def ms_of(x):
    return 5.27e17 * sqrt(4 * pi / x)


def natural(ms, eps, k):
    """Mass of a term with k vevs of size eps / sqrt(alpha'): 1/sqrt(alpha') = g M_P / 2 = 1.215e18 g_st GeV, while
    M_s = 5.27e17 g_st GeV is the scale of the unification formula. At most M_s."""
    return ms * min(1.0, UNIT * eps**k)


def pair(t, m, ms, susy):
    return DB[t] * (2 * log(ms / m) + log(ms / max(m, susy))) / 3 / 2 / pi


def solve(fixed, free, susy, x0):
    """Least largest miss in 1/alpha over 1/alpha_st in [x0 - 0.5, x0 + 0.5] and the free masses."""
    ms = ms_of(x0)
    r = INV - SM * log(ms / MZ) / 2 / pi - SUSY * log(ms / susy) / 2 / pi
    r = r - sum((pair(t, m(ms), ms, susy) for t, m in fixed), np.zeros(3))
    best = (99.0, None, None)
    lam = log(ms / susy)
    for low in itertools.product((0, 1), repeat=len(free)):  # lighter than the superpartners or not
        col, bnd, off = [], [], np.zeros(3)
        ok = True
        for t, s in zip(free, low, strict=True):
            top = log(ms / FLOOR[t])
            a, b = (max(lam, 0), top) if s else (0, min(lam, top))
            ok &= a <= b
            col.append(DB[t] / 2 / pi * (2 / 3 if s else 1))
            off = off + (DB[t] / 2 / pi * lam / 3 if s else 0)
            bnd.append((a, b))
        if not ok:
            continue
        a = np.array([*col, K]).T
        g = np.vstack([np.c_[a, -np.ones(3)], np.c_[-a, -np.ones(3)]])
        s = linprog(np.r_[np.zeros(len(free) + 1), 1], g, np.r_[r - off, off - r],
                    bounds=[*bnd, (max(5, x0 - 0.5), x0 + 0.5), (0, None)], method="highs")
        if s.status == 0 and s.x[-1] < best[0]:
            best = s.x[-1], s.x[-2], [ms * exp(-v) for v in s.x[: len(free)]]
    return best


def study(orders, susies, most=3, goal=0.5):
    copies = [(t, k) for t, ks in orders.items() for k in ks]
    out = {}
    for lab, su in susies.items():
        row = {}
        for n in range(most + 1):
            best = None
            for ch in sorted(set(itertools.combinations(copies, n))):
                rest = list(copies)
                for c in ch:
                    rest.remove(c)
                for m_s in su:
                    for e in EPS:
                        fixed = [(t, lambda ms, k=k, e=e: natural(ms, e, k)) for t, k in rest]
                        for x0 in range(6, 21, 2 if n > 1 else 1):
                            v = solve(fixed, [t for t, _ in ch], m_s, x0)
                            if v[1] is not None and (best is None or v[0] < best["miss"] - 1e-6):
                                best = {"miss": round(float(v[0]), 3), "eps": e, "1/alpha_st": round(float(v[1]), 2),
                                        "susy": m_s,
                                        "chosen": [f"{t} (k={k}) {m:.1e}" for (t, k), m in zip(ch, v[2], strict=True)]}
                    if best and best["miss"] < 1e-3:
                        break
            row[n] = best
            print(lab, n, best, flush=True)
            if best and best["miss"] <= goal:
                break
        out[lab] = row
    return out


def main(out, *names):
    res = {}
    for a in names:
        a, *few = a.split("@")
        n, o = a.split("=")
        orders = {t.split(":")[0]: [int(k) for k in t.split(":")[1].split(",")] for t in o.split(";")}
        print(n, orders)
        res[n] = {"orders": orders} | study(orders, {k: v for k, v in {
            "1e3 to 1e4": (1e3, 1e4), "1e9": (1e9,), "1e10": (1e10,), "2e11": (2e11,), "2e12": (2e12,)}.items() if not few or k in few[0].split(",")})
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo, indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
