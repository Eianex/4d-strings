# ruff: noqa: E501
r"""Best possible force miss of every stored A2^3 content when each extra pair weighs between LOW and 1 string scale (task controlled-sets, part 1).

One loop, k = (2, 2, 10/3), no string thresholds, one common superpartner mass m_S (scalars of the extra pairs split by less than their mass, so no
second scale), M_s = 5.27e17 g_st GeV. The content is the stored list of extra pairs after the broken vectors have eaten theirs. The miss is the
smallest largest error of the three 1/alpha; the string coupling is free. A linear programme: every pair type has a total log between 0 and N ln(1/LOW).
"heavy" is the lowest m_i / M_s that a content needs for a miss of 0.5 with its superpartners at 3 TeV and at the best m_S.
Run: python FILE OUT.json
"""

import ast
import json
import sys
from math import log, pi, sqrt
from pathlib import Path

import a2cubed_rank_tests as rt
import numpy as np
from scipy.optimize import linprog

DATA = Path(__file__).resolve().parents[1] / "data"
NAMED = {v: k for k, v in rt.NAME.items()}
MS = [3e3, 1e5, 1e7, 1e9, 1e11]
LOWS = [0.1, 0.03, 0.01, 0.003, 1e-3, 1e-4, 1e-5, 1e-6]
NICK = {"551D40AD725A": "M1", "0D0A9B9832EE": "M2", "B565D9970A05": "M3", "C14C91A0588D": "M4", "E62FC0CF2572": "M5", "E16B8B00F3E2": "M6", "0EF54B38C4FD": "M7", "5FFD60EB0115": "M11", "681DC3917E31": "M12"}


def typ(s):
    return NAMED[s] if s in NAMED else tuple(ast.literal_eval(s if s.startswith("(") else f"({s})"))


def contents():
    """{key: {type: pairs}} of all the stored lists; the source of each."""
    out, src = {}, {}

    def put(key, p, where):
        if key not in out:
            out[key], src[key] = {typ(k): n for k, n in p.items() if n > 0}, where

    for f in ("a2cubed_filters_all", "wide2_filters", "other_torsions_filters"):
        for k, r in json.load(open(DATA / f"{f}.json")).items():
            put(k, r["forces"]["pairs"], f)
    for f in ("wide2", "wide2_b", "wide2_c"):
        for m in json.load(open(DATA / f"{f}.json"))["models"]:
            put(m["key"], {a.split(":")[0]: int(a.split(":")[1]) for a in m["pairs left"].split()}, f)
    for m in json.load(open(DATA / "a2cubed_wide.json"))["models"]:
        put(m["key"], m["extra pairs (l1, l2, 2T, 6Y)"], "a2cubed_wide, eaten pairs not taken off")
    return out, src


def best(pairs, ms, low, masses=False):
    """(least miss, total logs by type)."""
    ts = list(pairs)
    b = np.array([rt.db(t) for t in ts], float).reshape(-1, 3).T / 2 / pi
    got = (9e9, None, None)
    for x in np.arange(6, 25.1, 1.0):                             # M_s depends on the coupling: a grid, and x free inside each step
        big = 5.27e17 * sqrt(4 * pi / x)
        r = rt.INV - rt.SM * log(big / rt.MZ) / 2 / pi - rt.SUSY * log(big / ms) / 2 / pi
        g = np.c_[b, rt.K, -np.ones(3)]
        h = np.c_[-b, -rt.K, -np.ones(3)]
        s = linprog(np.r_[np.zeros(len(ts) + 1), 1], A_ub=np.r_[g, h], b_ub=np.r_[r, -r],
                    bounds=[(0, pairs[t] * log(1 / low)) for t in ts] + [(x - 0.5, x + 0.5), (0, None)], method="highs")
        if s.status == 0 and s.fun < got[0]:
            got = (float(s.fun), float(s.x[-2]), {rt.name(t): round(float(v), 2) for t, v in zip(ts, s.x, strict=False) if v > 1e-6})
    return got if masses else got[0]


def natural(pairs, ms):
    return best({t: 0 for t in pairs}, ms, 0.5)


def main(out):
    cs, src = contents()
    memo, res = {}, {}
    for k, p in cs.items():
        key = tuple(sorted(p.items()))
        if key not in memo:
            free = {m: best(p, m, 0.01) for m in MS}
            m0 = min(free, key=free.get)
            a = best(p, 3e3, 0.01, True)
            memo[key] = {"pairs": {rt.name(t): n for t, n in p.items()}, "P": sum(p.values()), "miss at 3 TeV": round(a[0], 2), "1/alpha_st at 3 TeV": round(a[1], 1), "logs at 3 TeV": a[2],
                         "miss at best m_S": round(free[m0], 2), "best m_S": m0, "largest m_S with 0.5": max((m for m in MS if free[m] <= 0.5), default=None),
                         "heavy, 3 TeV": next((v for v in LOWS if best(p, 3e3, v) <= 0.5), None)}
            print(len(memo), k, memo[key], flush=True)
        res[k] = {"name": NICK.get(k), "source": src[k], **memo[key]}
    json.dump({"note": __doc__, "contents": res}, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(sys.argv[1])
