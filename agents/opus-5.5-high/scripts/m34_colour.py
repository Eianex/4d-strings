# ruff: noqa: E501, E741
"""Can the coloured extra pairs of M34 be light enough for the forces?  D = 0 with the anomalous U(1) and F = 0 against small coloured masses (task m34-base).

Six neutral values give a coloured pair a mass at three fields: 314 (pairs of hypercharge 1/6), 323, 324, 130, 133, 134 (d pairs).
1. all six off: is D = F = 0 (cubic terms: none alone) possible?   2. least size of the largest of the six.   3. least number of coloured pairs with a mass of few values (Koenig: rows and columns that cover them).
4. best miss of the forces when that least number is heavy and every other pair is free.
Run: python m34_colour.py [OUT.json]       (about three minutes)
"""

import json
import sys

import m34_sets as S
import numpy as np
from m32_forces import bare, top
from m34_bl import PAIR
from m34_engine import load
from m34_forces import KIND, KY
from m34_orders import Terms, cached, fields, neutral
from m34_sets import Program
from scipy.optimize import linprog

CUBIC = (314, 323, 324, 130, 133, 134)


def coloured(s, odd, T, L):
    out = {}
    for A, B in ((fields(s, "x"), fields(s, "~x")), *((fields(s, "d", odd, q), fields(s, "~d", odd, q)) for q in (0, 1))):
        for i in A:
            for j in B:
                m = [m for l in T.coupled((i, j), L).values() for m in l]
                if m:
                    out[i, j] = m
    return out


def cover(p, B, most):
    z = {a: p.new() for k in B for a in (("r", k[0]), ("c", k[1]))}
    for (i, j), ms in B.items():
        for m in ms:
            p.add({p.mono(m): -1, z["r", i]: 1, z["c", j]: 1}, 0, np.inf)
    p.add({v: 1 for v in z.values()}, -np.inf, most)


def cap(p, t):
    N = len(p.on)
    for i in CUBIC:
        p.add({N + p.at[i]: 1}, 0, t)


def forces(ms, v, heavy, size, err=None):
    """Best miss with `heavy` coloured d pairs at the mass of a cubic term with X = size; every other pair free between m_S and the string scale, the 3 + 6 chiral pairs not above v."""
    con = [("d", heavy, True), ("d", 6 - heavy, False), ("x", 2, False), ("e", 2, False), ("H", 2, False), ("2_0", 6, False), ("1.2", 15, False), ("3", 24, False), ("2_0", 3, None), ("3", 6, None)]
    M, best = np.array([KIND[k] for k, _, _ in con]), (9e9, 0)
    for x in np.arange(1, 40, .5):
        T = np.log(top(x) / ms) / 2 / np.pi
        Tv = np.log(top(x) / max(v, ms)) / 2 / np.pi
        m = 1.94e17 * np.sqrt(4 * np.pi / x) * np.sqrt(size)
        Th = max(np.log(top(x) / m) / 2 / np.pi, 0)
        b = [(0, n * Th) if f else (n * Tv, n * T) if f is None else (0, n * T) for _, n, f in con]
        r = bare(x, ms) - x * np.array([KY, 1, 1])
        z = linprog(np.r_[np.zeros(len(con)), 1], A_ub=np.c_[np.vstack([M.T, -M.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*b, (0, None)])
        best = min(best, (round(float(z.fun), 2), float(x)))
    return best


def largest(f):
    lo, hi = 3., 12.
    while hi - lo > .05:
        m = (lo + hi) / 2
        lo, hi = (m, hi) if f(10**m) < .5 else (lo, m)
    return 10**lo


if __name__ == "__main__":
    s, odd = load()
    on = [i for i in neutral(s, odd) if i not in PAIR]
    T = Terms(s, on, 3)
    W = cached("W6.pkl", lambda: S.superpotential(T, on))
    S.X0, S.X1, res = 1e-4, 6., {}

    def run(f, topF=3, limit=100):
        p = Program(s, on, W, topF, False)
        f(p)
        return p.solve(np.ones(len(on)), limit)
    for topF in (2, 3):
        r = run(lambda p: [p.off((i,)) for i in CUBIC], topF)
        res["all six off, " + ("D = 0 only" if topF == 2 else "D = 0 and cubic F")] = r[0] or f"none (status {r[1]})"
    lo, hi = 0., 6.
    while hi - lo > .02:
        t = (lo + hi) / 2
        r = run(lambda p, t=t: cap(p, t))
        if r[0]:
            hi, res["example"] = t, {i: round(x, 3) for i, x in r[1].items()}
        else:
            assert r[1] == 2, r
            lo = t
    res["least size X of the largest of the six"] = [lo, hi]
    for L in (1, 3, 4):
        B = coloured(s, odd, T, L)
        for n in range(9):
            r = run(lambda p, B=B, n=n: cover(p, B, n))
            if r[0]:
                res[f"least number of coloured pairs with a mass of at most {L} values"] = [n, r[0]]
                break
            assert r[1] == 2, r
    for k, v in res.items():
        print(k, v, flush=True)
    n = res["least number of coloured pairs with a mass of at most 1 values"][0]
    for v in (1e10, 1e12, 1e14, 1e16):
        for h in {n, 2}:
            r = [(f"{ms:.0e}", *forces(ms, v, h, res["least size X of the largest of the six"][0] if h == n else .03)) for ms in (3e3, 1e6, 1e8, 1e9, 1e10, 7e10)]
            res[f"forces, {h} coloured pairs heavy, B + L broken at {v:.0e}"] = r
            print(f"{h} coloured pairs heavy, B + L broken at {v:.0e}: (m_S, miss, x)", r, flush=True)
    size = res["least size X of the largest of the six"][0]
    for v in (1e10, 1e12, 1e14, 1e16):
        res[f"largest m_S with miss below 0.5, B + L broken at {v:.0e}: 0, 1, 2 coloured pairs heavy"] = r = [largest(lambda ms, v=v, h=h, z=z: forces(ms, v, h, z)[0]) for h, z in ((0, 1.), (1, size), (2, .03))]
        print(f"largest m_S, B + L broken at {v:.0e}, with 0, 1, 2 coloured pairs heavy:", [f"{x:.1e}" for x in r], flush=True)
    if len(sys.argv) > 1:
        json.dump(res, open(sys.argv[1], "w"), indent=0)
