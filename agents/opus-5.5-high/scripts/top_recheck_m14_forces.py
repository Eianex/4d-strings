# ruff: noqa: E501
"""Forces of M14 at one loop when the pairs without a mass term under B + L - 2Y (two d, one e) are light (task top-recheck).

k = (2, 2, 10/3), no thresholds, superpartners at MS (their best value of the list), M_s = 5.27e17 g GeV; the other eleven pairs between LOW and 1 string scale.
Each light pair weighs AT MOST the mass of the first column and no less than 1 TeV. The miss is the largest error of the three 1/alpha.
Run: python FILE OUT.json
"""

import json
import sys
from math import log, pi, sqrt

import a2cubed_rank_tests as rt
import controlled_sets_forces as cf
import numpy as np
from scipy.optimize import linprog

T = {v: k for k, v in rt.NAME.items()}


def best(rows, ms):
    """rows: (type, least mass, largest mass) with masses in GeV, or in string units when below 1."""
    b = np.array([rt.db(T[t]) for t, _, _ in rows], float).reshape(-1, 3).T / 2 / pi
    got = (9e9,)
    for x in np.arange(1, 25.1, 0.5):
        big = 5.27e17 * sqrt(4 * pi / x)
        r = rt.INV - rt.SM * log(big / rt.MZ) / 2 / pi - rt.SUSY * log(big / ms) / 2 / pi
        g, h = np.c_[b, rt.K, -np.ones(3)], np.c_[-b, -rt.K, -np.ones(3)]
        lim = [(max(0.0, -log(hi / (1 if hi <= 1 else big))), -log(lo / (1 if lo < 1 else big))) for _, lo, hi in rows]
        s = linprog(np.r_[np.zeros(len(rows) + 1), 1], A_ub=np.r_[g, h], b_ub=np.r_[r, -r], bounds=[*lim, (x - 0.25, x + 0.25), (0, None)], method="highs")
        if s.status == 0 and s.fun < got[0]:
            got = (round(float(s.fun), 3), ms, round(float(s.x[-2]), 2), {f"{t}{i}": f"{float(np.exp(-v)) * big:.1e}" for i, ((t, _, _), v) in enumerate(zip(rows, s.x, strict=False)) if v > 1e-6})
    return got


def main(out):
    pairs = cf.contents()[0]["40658D881442"]
    n = {rt.name(t): k for t, k in pairs.items()}
    print(n)
    res = {"pairs": n}
    for low in (0.01, 1e-3):
        for top in (1e3, 1e5, 1e8, 1e11, 1e14, None):
            rows = []
            for t, k in n.items():
                free = {"d": 2, "e": 1}.get(t, 0) if top else 0
                rows += [(t, 999.0, top)] * free + [(t, low, 1.0)] * (k - free)
            z = min((best(rows, ms) for ms in (1e3, 3e3, 1e4, 1e5, 1e6, 1e7, 1e9, 1e11)), key=lambda v: v[0])
            res[f"others above {low}, light pairs at most {top} GeV"] = z
            print(low, top, z)
    with open(out, "w") as f:
        f.write(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
