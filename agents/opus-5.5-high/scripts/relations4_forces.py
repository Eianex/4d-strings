# ruff: noqa: E501, E741
r"""Which of the 34 contents can close the three forces with every mass between the scale of the superpartners and the string scale (task relations-4, part 2a).

One loop, no string thresholds, levels (1, 1, 5/3).  For each content and pattern of light pairs (mass from K, at m_S) the other pairs, eaten ones taken off, have a free mass between m_S and the string scale.
For a grid of the common 1/alpha = x and of m_S the least largest error of the three 1/alpha is a linear programme in the logarithms of the masses, so "never" is a statement about all masses at once.
Also: the same with every mass above LOW string units, the largest x with an error of at most 0.5, the least total logarithm, and the weights of the dual solution (the inequality that forbids it).
Run: python FILE TABLE.json CACHE.jsonl OUT.json
"""

import json
import sys
from collections import Counter
from math import log, pi, sqrt

import numpy as np
from relations3_forces import INV, KIND, LEVEL, MZ, SM, SUSY, slope
from scipy.optimize import linprog

TY = {"Q": (1, 0, 1, -1), "u": (0, 1, 0, 4), "d": (0, 1, 0, -2), "e": (0, 0, 0, -6), "L": (0, 0, 1, 3), "8": (1, 1, 0, 0), "W": (0, 0, 2, 0)}
B = {k: np.array([float(z) for z in slope(k)]) / 2 / pi for k in KIND}


def pairs(r):
    """Extra pairs (fields for the real kinds) of a content after the Higgs pair and the eaten ones are taken off."""
    ty, ea = Counter(tuple(t) for t in r["type"]), Counter(tuple(t) for t in r["eaten"])
    return {k: n for k, t in TY.items() if (n := ty[t] - ea[t] - (k == "L")) > 0}


def least(heavy, light, x, ms, low, cap=None):
    """(least largest error, logs by kind, dual) at 1/alpha = x, masses from max(LOW, m_S) to 1 in string units; with CAP the least total logarithm at that error instead."""
    big = 5.27e17 * sqrt(4 * pi / x)
    r = INV - SM * log(big / MZ) / 2 / pi - SUSY * log(big / ms) / 2 / pi - x * LEVEL - sum((n * B[k] * log(big / ms) for k, n in light.items()), np.zeros(3))
    ks, top = list(heavy), min(log(1 / low), log(big / ms)) if low else log(big / ms)
    a = np.array([B[k] for k in ks]).reshape(-1, 3).T
    A = np.r_[np.c_[a, -np.ones(3)], np.c_[-a, -np.ones(3)]]
    c = np.r_[np.zeros(len(ks)), 1] if cap is None else np.r_[np.ones(len(ks)), 0]
    s = linprog(c, A_ub=A, b_ub=np.r_[r, -r], bounds=[(0, heavy[k] * top) for k in ks] + [(0, cap)], method="highs")
    return None if s.status else (float(s.fun), dict(zip(ks, np.round(s.x[:-1], 2).tolist(), strict=True)), s.ineqlin.marginals[:3] - s.ineqlin.marginals[3:])


def scan(heavy, light, low, ms=(1e3, 3e3, 1e4), first=0.5):
    """Best error over x >= FIRST and m_S; the range of x with an error of at most 0.5."""
    best, ok = (99,), []
    for x in np.arange(first, 26.01, 0.25):
        for m in ms:
            z = least(heavy, light, x, m, low)
            if z[0] < best[0] - 1e-9:
                best = z[0], float(x), m, z[1], np.round(z[2], 3).tolist()
            if z[0] <= 0.5:
                ok.append(float(x))
    return {"least error": round(best[0], 3), "at 1/alpha": best[1], "m_S": best[2], "logs": {k: v for k, v in best[3].items() if v}, "dual (colour, weak, hypercharge)": best[4], "1/alpha with error below 0.5": [min(ok), max(ok)] if ok else None}


def main(table, cache, out):
    cs = {r["key"]: r for r in map(json.loads, open(cache))}
    res = []
    for r in json.load(open(table))["rows"]:
        if r["stops at"] != "passes":
            continue
        ex = pairs(cs[r["key"]])
        for p, v in r["patterns"].items():
            if not v["D with hidden steps"]:
                continue
            light = json.loads(p)
            heavy = {k: n - light.get(k, 0) for k, n in ex.items() if n - light.get(k, 0) > 0}
            o = {"key": r["key"], "light": light, "heavy": heavy, "free - F": v["free - F"]}
            o["masses above m_S"] = scan(heavy, light, 0)
            o["masses above m_S, 1/alpha above 4"] = scan(heavy, light, 0, first=4)
            for low in (1e-2, 1e-4, 1e-6):
                o[f"masses above {low:.0e}, 1/alpha above 4"] = scan(heavy, light, low, first=4)["least error"]
            o["superpartners up to 1e10 GeV, 1/alpha above 4"] = scan(heavy, light, 0, (1e3, 1e4, 1e5, 1e6, 1e8, 1e10), 4)["least error"]
            t = [(z[0], float(x), m, z[1]) for x in np.arange(4, 26, 0.5) for m in (1e3, 1e4) if (z := least(heavy, light, x, m, 0, 0.5))]
            o["least total log for an error of 0.5, 1/alpha above 4"] = min(t, key=lambda z: z[0]) if t else None
            res.append(o)
            print(o["key"], light, heavy, o["masses above m_S"]["least error"], o["masses above m_S, 1/alpha above 4"], [o[k] for k in o if k.startswith("masses above 1e") or k.startswith("super")], o["least total log for an error of 0.5, 1/alpha above 4"], flush=True)
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
