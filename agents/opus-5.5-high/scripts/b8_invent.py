# ruff: noqa: E501
"""Do invented contents fit the three forces as well as B8CDD4279DA2? (task b8-hidden, point 5). One loop.

1000 contents, seed 7130: 11 to 18 extra pairs, each of a random type among e, L, d, Q, u; the order of each copy is drawn from the list of B8 for its type; same thresholds.
Below a mass M and for given x, m_S a copy adds s lambda / 2 pi to the three inverse couplings, lambda = 2/3 ln(M_s/M) + 1/3 ln(M_s/max(M, m_S)), s = its indices: everything is linear.
free   one free mass for each type (linear programme in lambda): least miss for each m_S over a grid of x
n      copies with a chosen mass, the others natural (U eps^k): least miss over the grid (x, eps, m_S). n = 0, 1 exact in the mass, n = 2 exact in one and 25 values of the other, stops at 0.05
All grids are the same for B8 and for the invented ones. Floors: 2.5 TeV with colour, 1 TeV without.
Run: python FILE OUT.json [NUMBER]
"""

import itertools
import json
import sys
from math import log, pi

import a2cubed_two_loops as a
import numpy as np
from b8_forces import DELTA, FLOOR, GRID, LU, ORDERS, SEVEN, XMIN
from b8_thresholds import guard
from scipy.optimize import linprog

T = ("e", "L", "d", "Q", "u")
S = {t: a.piece(*a.EXTRA[t], "f")[0] * 3 / 2 for t in T}


class Grid:
    def __init__(self, xs, es, ms):
        x, e, m = (v.ravel() for v in np.meshgrid(xs, es, np.log(ms), indexing="ij"))
        t = a.Model(content={}, delta=DELTA, loops=1)
        self.x, self.e, self.m = x, e, m
        self.end = t.end(x)
        # Standard Model to M_s with the superpartners from m_S
        inv = t.y0[:3] - (a.SM[0] * (self.end - t.t0)[:, None] + (self.end - m)[:, None] * t.b[0]) / 2 / pi
        self.f0 = inv - t.k * x[:, None] - t.shift

    def lam(self, logm):
        logm = np.minimum(logm, self.end)
        return 2 / 3 * (self.end - logm) + 1 / 3 * (self.end - np.maximum(logm, self.m))


def line(f, s, top):
    """min over 0 <= l <= top of max |f - s l| (rows), exact: the minimum of a convex piecewise linear function is at an end, a zero or a crossing."""
    c = [np.zeros(len(f)), top]
    with np.errstate(divide="ignore", invalid="ignore"):
        for i in range(3):
            c.append(f[:, i] / s[i])
            for j in range(i):
                c += [(f[:, i] - f[:, j]) / (s[i] - s[j]), (f[:, i] + f[:, j]) / (s[i] + s[j])]
    best = np.full(len(f), np.inf)
    for v in c:
        u = np.clip(np.nan_to_num(v, nan=0.0, posinf=0.0, neginf=0.0), 0, top)
        best = np.minimum(best, np.abs(f - u[:, None] * s).max(1))
    return best


def chosen(g, orders, most=2):
    s = {t: S[t] / 2 / pi for t in T}
    nat = {k: g.lam(g.end + LU + g.e * k) for k in {k for o in orders.values() for k in o}}
    f = g.f0.copy()
    for t, o in orders.items():
        for k in o:
            f -= nat[k][:, None] * s[t]
    top = {t: g.lam(np.full(len(g.x), log(FLOOR[t]))) for t in T}
    out = [float(np.abs(f).max(1).min())]
    copies = [(t, k) for t, o in orders.items() for k in o]
    off = {c: f + nat[c[1]][:, None] * s[c[0]] for c in set(copies)}
    out.append(min(float(line(v, s[t], top[t]).min()) for (t, _), v in off.items()))
    if most > 1:
        best = np.inf
        for c, d in sorted(set(itertools.combinations(sorted(copies), 2))):
            h = off[c] + nat[d[1]][:, None] * s[d[0]]
            for u in np.linspace(0, 1, 25):
                if best <= 0.05:
                    break
                best = min(best, float(line(h - (u * top[c[0]])[:, None] * s[c[0]], s[d[0]], top[d[0]]).min()))
        out.append(best)
    return out


def free(g, orders):
    """{m_S: least miss} with one mass for each type."""
    ty = [t for t in T if orders.get(t)]
    a0 = np.array([len(orders[t]) * S[t] / 2 / pi for t in ty]).T
    m = len(ty)
    A = np.block([[-a0, -np.ones((3, 1))], [a0, -np.ones((3, 1))]])
    tops = np.array([g.lam(np.full(len(g.x), log(FLOOR[t]))) for t in ty]).T
    out = {}
    for ms in np.unique(g.m):
        best = np.inf
        for i in np.flatnonzero(g.m == ms):
            r = linprog(np.r_[np.zeros(m), 1], A, np.r_[-g.f0[i], g.f0[i]], bounds=[*((0, v) for v in tops[i]), (0, None)], method="highs")
            best = min(best, r.fun)
            if best < 1e-6:
                break
        out[f"{np.exp(ms):.0e}"] = round(float(best), 3)
    return out


def main(path, number=1000):
    guard(119)
    g = Grid(np.linspace(XMIN, 20, 25), np.linspace(log(0.03), log(0.6), 10), GRID)
    g1 = Grid(np.linspace(XMIN, 20, 73), np.linspace(log(0.03), log(0.6), 10), GRID)
    h = Grid(np.linspace(XMIN, 20, 10), [0.0], GRID[::3])
    rng = np.random.default_rng(7130)
    res = {"B8": {}, "invented": []}
    for name, o in (("lowest orders", ORDERS), ("second Q at order 7", SEVEN)):
        res["B8"][name] = {"n = 0, 1, 2": [*chosen(g1, o, 1), chosen(g, o)[2]], "free": free(h, o)}
    print(json.dumps(res["B8"]), flush=True)
    for i in range(int(number)):
        t = rng.choice(T, rng.integers(11, 19))
        o = {k: tuple(sorted(int(v) for v in rng.choice(ORDERS[k], int((t == k).sum())))) for k in T if (t == k).any()}
        res["invented"].append({"content": {k: len(v) for k, v in o.items()}, "n": [round(v, 3) for v in (*chosen(g1, o, 1), chosen(g, o)[2])], "free": free(h, o)})
        o = {k: tuple(sorted(int(v) for v in rng.choice(SEVEN[k], len(v)))) for k, v in o.items()}
        res["invented"][-1]["n, Q orders 1 or 7"] = [round(v, 3) for v in chosen(g1, o, 1)]
        if i % 100 == 99:
            print(i + 1, flush=True)
    r = res["invented"]
    n = np.array([x["n"] for x in r])
    b = np.array(res["B8"]["lowest orders"]["n = 0, 1, 2"])
    b7, n7 = res["B8"]["second Q at order 7"]["n = 0, 1, 2"], np.array([x["n, Q orders 1 or 7"] for x in r])
    fb = res["B8"]["lowest orders"]["free"]
    res["summary"] = {
        "invented with a miss not above that of B8, n = 0, 1, 2": [int((n[:, j] <= b[j] + 1e-3).sum()) for j in range(3)],
        "invented within 0.5, n = 0, 1, 2": [int((n[:, j] <= 0.5).sum()) for j in range(3)],
        "median miss of the invented, n = 0, 1, 2": np.median(n, 0).round(3).tolist(),
        "B8, n = 0, 1, 2": b.round(3).tolist(),
        "Q orders 1 or 7: B8, invented not above it, invented within 0.5, n = 0, 1": [[round(b7[j], 3), int((n7[:, j] <= b7[j] + 1e-3).sum()), int((n7[:, j] <= 0.5).sum())] for j in range(2)],
        "free masses: B8": fb,
        "free masses: invented within 0.5 at every m_S": sum(max(x["free"].values()) <= 0.5 for x in r),
        "free masses: invented not worse than B8 at every m_S": sum(all(x["free"][k] <= v + 1e-3 for k, v in fb.items()) for x in r),
        "free masses: invented within 0.5 at some m_S": sum(min(x["free"].values()) <= 0.5 for x in r),
    }
    for x in r:
        x["free"] = list(x["free"].values())
    with open(path, "w", encoding="utf8", newline="\n") as fo:
        fo.write("{" + f'"B8": {json.dumps(res["B8"])},\n"summary": {json.dumps(res["summary"], indent=1)},\n"invented": [\n' + ",\n".join(json.dumps(x) for x in r) + "\n]}\n")
    print(json.dumps(res["summary"], indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:])
