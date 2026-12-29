# ruff: noqa: E501, E741
"""Forces of M34 with the pair masses that the orders give, not free ones (task m34-base).

One loop, no string thresholds.  Mass of a pair of order n: U s^n with U = 1.94e17 g GeV and one common size s of a value times its coefficient; every mass may move by a factor FREE up or down.
v: mass scale of the 3 pairs (1,2)_0 and 6 pairs (1,1)_{1/2} that weigh only when B + L breaks.  miss: largest error in 1/alpha.  The forces meet when miss < 0.5.
Run: python m34_forces.py [OUT.json]
"""

import json
import sys

import numpy as np
from m32_forces import MZ, bare, top
from scipy.optimize import linprog

KY = 31 / 15
KIND = {"d": (2 / 3, 0, 1), "x": (1 / 6, 0, 1), "e": (2, 0, 0), "H": (1, 1, 0), "2_0": (0, 1, 0), "1.2": (2 * .2**2, 0, 0), "3": (1 / 2, 0, 0)}  # (Y^2, weak, colour) of one pair
CHIRAL = [("2_0", 3), ("3", 6)]                                        # pairs whose mass needs B + L broken
FREE_CONTENT = {"d": 6, "x": 2, "e": 2, "H": 2, "2_0": 9, "1.2": 15, "3": 30}
ALL = {"d": [1, 1], "x": [], "e": [], "H": [], "2_0": [], "1.2": [], "3": []}


def solve(mass, ms, free, grid=None, chiral=None):
    """mass: [(kind, number, mass or None = free)].  Least miss over 1/alpha of the string and over the allowed factors."""
    best = (9e9,)
    M = np.array([KIND[k] for k, _, _ in mass])
    c = np.array([n for _, n, _ in mass], float)
    for x in np.arange(1, 40, .5) if grid is None else grid:
        T = np.log(top(x) / ms) / 2 / np.pi
        r = bare(x, ms) - x * np.array([KY, 1, 1])
        b = []
        for (_, _, m), n in zip(mass, c, strict=True):
            if m is None:
                b.append((0, n * T))
                continue
            m = m * np.sqrt(4 * np.pi / x)                              # U is written for g = 1
            lo, hi = (np.clip(np.log(top(x) / (m * f)) / 2 / np.pi, 0, T) for f in (free, 1 / free))
            b.append((n * lo, n * hi))
        z = linprog(np.r_[np.zeros(len(c)), 1], A_ub=np.c_[np.vstack([M.T, -M.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*b, (0, None)])
        if z.fun < best[0]:
            best = (float(z.fun), float(x), (bare(x, ms) - M.T @ z.x[:-1] - x * np.array([KY, 1, 1])).round(2).tolist())
    return best


def masses(orders, s, v):
    U = 1.94e17
    out = [(k, n, U * s**o) for k, d in orders.items() for o, n in d.items()]
    return out + [(k, n, v) for k, n in CHIRAL]


SETS = {
    "A": {"d": {1: 3, 2: 1, 4: 1, 7: 1}, "x": {1: 2}, "e": {7: 1, 10: 1}, "H": {4: 1, 5: 1}, "2_0": {2: 2, 6: 1, 7: 2, 8: 1}, "1.2": {1: 5, 5: 10}, "3": {2: 2, 5: 2, 6: 2, 7: 10, 8: 6, 10: 2}},
    "X": {"d": {1: 2, 2: 1, 4: 1, 5: 1, 6: 1}, "x": {6: 2}, "e": {1: 2}, "H": {4: 2}, "2_0": {2: 2, 5: 1, 6: 1, 10: 2}, "1.2": {1: 10, 6: 5}, "3": {2: 4, 5: 4, 6: 8, 7: 4, 8: 2, 10: 2}},
}

if __name__ == "__main__":
    res = {}
    print("colour and hypercharge alone:")
    free = [(k, n, None) for k, n in FREE_CONTENT.items()]
    for ms in (3e3, 1e9, 1e10, 7e10, 5e11):
        a = solve(free, ms, 1)
        ch = {k: FREE_CONTENT[k] - n for k, n in CHIRAL}
        row = {"all masses free": a[:2]}
        for v in (1e10, 1e12, 1e14):
            row[f"3 + 6 chiral pairs at {max(v, ms):.0e}"] = solve([(k, n, None) for k, n in (FREE_CONTENT | ch).items()] + [(k, n, max(v, ms)) for k, n in CHIRAL], ms, 1)[:2]
        res[f"free, m_S = {ms:.0e}"] = row
        print(f"m_S {ms:.0e}", {k: tuple(round(x, 2) for x in v) for k, v in row.items()})
    for name, o in SETS.items():
        for f in (1, 10):
            for s in (.1, .2, .3):
                r = []
                for ms in (3e3, 1e6, 1e9, 1e10, 7e10):
                    b = min((solve(masses(o, s, v), ms, f) + (v,) for v in (1e10, 1e12, 1e14, 1e16)), key=lambda t: t[0])
                    r.append((ms, round(b[0], 2), b[1], b[2], b[3]))
                res[f"set {name}, factor {f}, size {s}"] = r
                print("set", name, "factor", f, "size", s, *[f"m_S {a[0]:.0e}: miss {a[1]} x {a[2]} v {a[4]:.0e} {a[3]};" for a in r])
    assert MZ > 90
    if len(sys.argv) > 1:
        json.dump(res, open(sys.argv[1], "w"), indent=0)
