# ruff: noqa: E501, E741
r"""Sets of values of M43 with few free scales: D = 0, no lone cubic F term, top kept, no U(1) left  (task m43-proton, step 1b)

Free scales = values on minus rank of their charges.  With 0 of them 1 + k_Y = T_em / T_3 (mass-relation, R10600) has to hold for the masses of the set.
Sets: the programme of b_plus_l_colour.Setting.solve with random costs (few values wanted), then values are taken out one at a time while D = 0, the F rule and the rank of the charges stay.
For each: sizes by m43_proton.ascend with the masses free by FREE; pairs whose charges allow no mass are counted.
T_em / T_3 from below (one loop, measured forces, products of the Yukawas measured, mu of HIGGSINO) and from the string side (8/3).
Run: python FILE OUT.json WINDOW.json log10_m_S FREE SEEDS
"""
import json
import sys
import time

import numpy as np
from guarded_build_sets import recentre
from m43_proton import HIGGSINO, Bound, Couplings, String, ascend, bare, record
from scipy.optimize import linprog


def flat_ok(S, on):
    P = S.M.P[on]
    U = np.linalg.svd(S.M.P, full_matrices=False)
    B = U[2][U[1] > 1e-6]
    return linprog(np.zeros(len(on)), A_eq=B @ P.T, b_eq=-B @ S.M.P.sum(0) / 12, bounds=[(1e-4, 6)] * len(on)).status == 0


def scales(S, on):
    return len(on) - int(np.linalg.matrix_rank(S.M.P[on], tol=1e-6))


def lean(S, on, rng):
    """Take values out while everything stays; at most a few orders are tried."""
    best = on
    for _ in range(6):
        cur = list(on)
        for f in rng.permutation(on):
            t = [i for i in cur if i != f]
            if S.rank(t) == S.full and not S.lone(t) and flat_ok(S, t):
                cur = t
        if scales(S, cur) < scales(S, best):
            best = cur
        if not scales(S, best):
            break
    return best


def ratio(S, ms, x=20.):
    """T_em / T_3 in the notation of mass_relation.py, one loop, with the known matter alone."""
    b = 2 * np.pi * bare(x, ms)
    L = {"u": 2.1e-9, "d": 4.32e-9, "e": 1.68e-8}                          # products of the three Yukawas at tan beta = 10 (colour24_identity.py)
    u, d, e = (-np.log(v) for v in L.values())
    h = np.log(1.94e17 * 4 * np.pi / x / (HIGGSINO or ms))
    return float((8 / 3 * u + 2 / 3 * d + 2 * e - 6 * h + b[0] + b[1]) / (u + d - 3 * h + b[2]))


if __name__ == "__main__":
    a, t0, res, seen = sys.argv, time.time(), [], set()
    S, ms, free = String(a[2]), 10**float(a[3]), float(a[4])
    out = {"T_em / T_3 by x": {x: round(ratio(S, ms, x), 3) for x in (15., 20., 25., 30.)}, "1 + k_Y": 1 + S.kY}
    print(out, flush=True)
    for seed in range(int(a[5])):
        rng = np.random.default_rng(seed)
        on, why = S.s.solve(off=S.kill, limit=15, cost=rng.uniform(-.6, .4, len(S.s.on)))
        if on is None or S.rank(on) < S.full:
            continue
        on = sorted(int(i) for i in lean(S, on, rng))
        if tuple(on) in seen:
            continue
        seen.add(tuple(on))
        o = {"seed": seed, "values": len(on), "free scales": scales(S, on), "on": on}
        X = recentre(S.M, on)
        if X is None:
            continue
        K = Bound(S, on, 6)
        o["pairs without a mass"] = sum(s[3] is None for s in K.at(np.array([X[f] for f in on])))
        if not o["pairs without a mass"]:
            b = ascend(S.M, on, K, Couplings(S, on, 6), S.kY, ms, free, steps=60, weight=.3)
            o |= {"top share": K.share(b[3])[0]} | record(S, on, b, ms, 6)
        res.append(o)
        print(seed, o["values"], "free scales", o["free scales"], "without mass", o["pairs without a mass"], o.get("error (free 1, 3, 10)"), o.get("violations, factors (M_d floor, exchange QQQL, exchange uude, direct)"), o.get("M_d even"), round(time.time() - t0), flush=True)
        json.dump(out | {"sets": res}, open(a[1], "w"), separators=(",", ":"))
