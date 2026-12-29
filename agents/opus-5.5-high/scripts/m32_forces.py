# ruff: noqa: E501, E741
"""Can the forces of M32 meet for ANY masses of its extra pairs, as a function of m_S?  And the same counting for other contents (task m32-vacuum).

One loop, no string thresholds, string scale 5.27e17 g GeV, every extra pair between m_S and the string scale, miss = largest error in 1/alpha.
bound(): the short version.  Colour alone gives x >= A3 - n_c T and hypercharge alone x <= AY / k_Y, with T = ln(M / m_S) / 2 pi and
n_c = 2 n_Q + n_u + n_d the coloured extra pairs.
Run: python m32_forces.py [OUT.json]
"""

import json
import sys

import numpy as np
from scipy.optimize import linprog

A0, B0, B1, MZ = np.array([98.4, 29.58, 8.47]), np.array([41 / 6, -19 / 6, -7]), np.array([11, 1, -3]), 91.19
KIND = {"Q": (1 / 3, 3, 2), "u": (8 / 3, 0, 1), "d": (2 / 3, 0, 1), "e": (2, 0, 0), "H": (1, 1, 0), "2/6": (2 / 9, 0, 0), "3/6": (1 / 2, 0, 0), "4/6": (8 / 9, 0, 0)}
M32 = {"Q": 1, "d": 4, "H": 7, "e": 4, "2/6": 9, "3/6": 24, "4/6": 6}


def top(x):
    return 5.27e17 * np.sqrt(4 * np.pi / x)


def bare(x, ms):
    return A0 - B0 * np.log(ms / MZ) / 2 / np.pi - B1 * np.log(top(x) / ms) / 2 / np.pi


def miss(n, kY, ms, grid=None):
    """(least miss, x, {pair: common mass})"""
    best = (9e9,)
    M = np.array([KIND[k] for k in n])
    c = np.array(list(n.values()), float)
    for x in np.arange(1, 40, .25) if grid is None else grid:
        T = np.log(top(x) / ms) / 2 / np.pi
        r = bare(x, ms) - x * np.array([kY, 1, 1])
        z = linprog(np.r_[np.zeros(len(n)), 1], A_ub=np.c_[np.vstack([M.T, -M.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[(0, a * T) for a in c] + [(0, None)])
        if z.fun < best[0]:
            best = (float(z.fun), float(x), {k: float(top(x) * np.exp(-2 * np.pi * l / a)) for k, l, a in zip(n, z.x, c, strict=False)})
    return best


def heaviest(n, kY, ms, kind, err=0.5):
    """Largest possible (geometric mean) mass of the pairs of one kind, over x."""
    out = (0, 0)
    M = np.array([KIND[k] for k in n])
    c = np.array(list(n.values()), float)
    j = list(n).index(kind)
    for x in np.arange(1, 40, .25):
        T = np.log(top(x) / ms) / 2 / np.pi
        r = bare(x, ms) - x * np.array([kY, 1, 1])
        z = linprog(np.eye(len(n))[j], A_ub=np.vstack([M.T, -M.T]), b_ub=np.r_[r + err, -r + err], bounds=[(0, a * T) for a in c])
        if z.status == 0:
            out = max(out, (float(top(x) * np.exp(-2 * np.pi * z.fun / c[j])), float(x)))
    return out


def bound(kY, ms):
    """Least n_c allowed by colour and hypercharge alone."""
    f = lambda x: (bare(x, ms)[2] - x) / (np.log(top(x) / ms) / 2 / np.pi)       # noqa: E731
    xs = [x for x in np.arange(1, 40, .05) if bare(x, ms)[0] >= kY * x]
    return float(min(f(x) for x in xs)) if xs else None


if __name__ == "__main__":
    res = {"M32": [], "least coloured pairs": {}}
    for ms in (1e3, 3e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 5e11):
        m = miss(M32, 7 / 3, ms)
        h = {k: heaviest(M32, 7 / 3, ms, k) for k in ("Q", "d")} if m[0] < .5 else None
        res["M32"].append({"m_S": ms, "least miss": m[0], "x": m[1], "largest mean mass of the Q pair and of the d pairs, with x": h})
        print(f"{ms:.0e}", round(m[0], 2), m[1], h, "with every kind of pair at m_S" if m[0] > .5 else "")
    lo, hi = 3., 12.
    while hi - lo > .02:
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if miss(M32, 7 / 3, 10**mid)[0] < .5 else (lo, mid)
    res["largest m_S with miss below 0.5"] = 10**lo
    print("largest m_S", f"{10**lo:.1e}")
    for kY in (5 / 3, 7 / 3, 3, 11 / 3):
        res["least coloured pairs"][f"{kY:.3f}"] = {f"{ms:.0e}": bound(kY, ms) for ms in (3e3, 1e9, 1e11, 5e11)}
        print("k_Y", round(kY, 3), "2 n_Q + n_u + n_d at least", {k: round(v, 1) for k, v in res["least coloured pairs"][f"{kY:.3f}"].items()})
    res["stored strings of sixth-shifts"] = []
    for name, kY, *c in (("M32", 7 / 3, 1, 0, 4, 4, 8), ("SU(5) x SU(4)", 46 / 15, 1, 1, 4, 8, 7), ("SU(6)", 3, 1, 3, 5, 17, 10), ("4", 3, 1, 0, 7, 13, 12), ("5", 59 / 21, 1, 2, 6, 8, 12),
                         ("6", 3, 2, 5, 15, 22, 18), ("7", 3, 2, 4, 16, 16, 18), ("8", 11 / 3, 2, 3, 6, 22, 7), ("M30", 3, 2, 7, 13, 28, 18)):
        n = {k: v - (k == "H") for k, v in zip(("Q", "u", "d", "e", "H"), c, strict=True) if v}
        lo, hi = 2.5, 14.
        while hi - lo > .05:
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if miss(n, kY, 10**mid)[0] < .5 else (lo, mid)
        xs = [float(x) for x in np.arange(1, 25, .5) if miss(n, kY, 1e11, [x])[0] < .5]
        r = {"string": name, "k_Y": kY, "extra [Q, u, d, e, H]": c, "n_c": 2 * c[0] + c[1] + c[2], "largest m_S": 10**lo, "least miss at m_S = 1e11": miss(n, kY, 1e11)[0], "1/alpha allowed at 1e11": [min(xs), max(xs)] if xs else None}
        res["stored strings of sixth-shifts"].append(r)
        print(r)
    if len(sys.argv) > 1:
        json.dump(res, open(sys.argv[1], "w"), indent=0)
