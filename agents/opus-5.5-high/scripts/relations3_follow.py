# ruff: noqa: E501
r"""The characters kept by relations3_order9.py (one class per kind, none of QQQL, uude, udd, QdL, LHu in W, D = 0 with every charge broken) against the forces and the count of F equations (task relations-3).

forces   least miss in 1/alpha at one loop, no string thresholds: the pairs with mass from K (and the superpartners) between 1 and 10 TeV, every other extra pair between LOW and 1 string scale; free masses, so a lower bound
Run: python FILE forces CACHE.jsonl FOUND.jsonl OUT.json
"""

import json
import sys
from collections import Counter
from math import log, pi, sqrt

import a2cubed_rank_tests as rt
import numpy as np
from relations3_order9 import FAM, HU, ONE, D, E, L, Q, U, bar
from scipy.optimize import linprog

NAME = {"Q": Q, "u": U, "d": D, "L": L, "e": E}
GRID = np.arange(1, 26.1, 0.5)


def kind(k):
    return NAME.get(k) or tuple(int(v) for v in k.strip("()").split(","))


def pairs(r):
    """Extra pairs of a content (single fields for real kinds), Higgs pair and eaten pairs taken off."""
    n, e, out = Counter(tuple(t) for t in r["type"]), Counter(tuple(t) for t in r["eaten"]), {}
    for t in n:
        if t == ONE or t in (HU, tuple(bar(Q)), bar(U), bar(D), bar(E)) or bar(t) in out:
            continue
        if t == bar(t):
            out[t] = n[t] - e[t]
        else:
            out[t] = min(n[t] - e[t], n[bar(t)] - e[bar(t)]) - (t == L)
            assert t not in FAM or n[t] - e[t] - n[bar(t)] + e[bar(t)] == (3 if t != L else 3), (t, n)
    return {t: v for t, v in out.items() if v}


def miss(all_, light, low, ms=(1e3, 1e4)):
    b = {t: np.array(rt.db(t), float).reshape(-1) / 2 / pi for t in all_}
    heavy = {t: n - light.get(t, 0) for t, n in all_.items() if n > light.get(t, 0)}
    assert all(light[t] <= all_.get(t, 0) for t in light), (light, all_)
    ts, best = list(heavy), (99.0,)
    lt = sum((n * b[t] for t, n in light.items()), np.zeros(3))
    for x0 in GRID:
        big = 5.27e17 * sqrt(4 * pi / x0)
        r = rt.INV - rt.SM * log(big / rt.MZ) / 2 / pi
        g = np.c_[np.array([b[t] for t in ts]).reshape(-1, 3).T, rt.SUSY / 2 / pi + lt, rt.K, np.zeros(3)]
        m = np.c_[np.zeros((3, len(ts) + 2)), np.ones(3)]
        s = linprog(np.r_[np.zeros(len(ts) + 2), 1], A_ub=np.r_[g - m, -g - m], b_ub=np.r_[r, -r], method="highs",
                    bounds=[(0, heavy[t] * log(1 / low)) for t in ts] + [(log(big / ms[1]), log(big / ms[0])), (x0 - 0.25, x0 + 0.25), (0, None)])
        if s.status == 0 and s.x[-1] < best[0] - 1e-9:
            best = round(float(s.x[-1]), 3), round(float(s.x[-2]), 2)
    return best


def forces(cache, found, out):
    cs = {r["key"]: r for r in map(json.loads, open(cache))}
    res = []
    for r in map(json.loads, open(found)):
        c = Counter((json.dumps(f["from K"], sort_keys=True), f["mu from K"]) for f in r["found"] if f["D"] == "every charge broken")
        p = pairs(cs[r["key"]]) if c else {}
        for (k, mu), n in c.items():
            light = {kind(a): v for a, v in json.loads(k).items()}
            res.append({"key": r["key"], "from K": json.loads(k), "mu from K": mu, "characters": n, "pairs": {str(a): b for a, b in p.items()}, "miss above 0.01": miss(p, light, 0.01), "miss above 1e-4": miss(p, light, 1e-4)})
    res.sort(key=lambda z: z["miss above 0.01"][0])
    json.dump(res, open(out, "w"), indent=0)
    for z in res[:40]:
        print(z["key"], z["from K"], "mu", "K" if z["mu from K"] else "W", z["characters"], "miss", z["miss above 0.01"], z["miss above 1e-4"])


if __name__ == "__main__":
    {"forces": forces}[sys.argv[1]](*sys.argv[2:])
