# ruff: noqa: E501
"""One-loop forces of contents 16 and 18 (28 and 51 as controls) for a2cubed-16-18, k = (2, 2, 10/3).

Miss = least largest |difference| in 1/alpha over 1/alpha_st in [5, 25], one mass for each chosen copy between its floor and M_s,
the other copies at M_s. Floors: 1 TeV (no colour), 2.5 TeV or 1e16 GeV (colour). A pair lighter than m_S has its scalars at m_S.
Certificate: weights (2, 3, -3) for (colour, weak, Y) remove 1/alpha_st, d and L pairs; what is left bounds the miss from below.
Run: python FILE THRESHOLDS.json OUT.json   (THRESHOLDS from a2cubed_thresholds_formula.py scan)
"""

import itertools
import json
import sys
from math import log, pi, sqrt

import a2cubed_rank_tests as rt
import numpy as np
from scipy.optimize import linprog

T = {"Q": (0, 1, 1, 1), "u": (1, 0, 0, -4), "d": (1, 0, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6), "W": (0, 0, 2, 0),
     "six": (2, 0, 0, -2)}
PAIRS = {28: {"d": 9, "L": 8, "e": 7, "six": 1, "W": 1}, 51: {"e": 11, "L": 10, "d": 5, "u": 1, "W": 2},
         16: {"d": 9, "L": 10, "e": 5}, 18: {"d": 6, "L": 9, "e": 7, "W": 1}}
LAM = np.array([2, 3, -3])
COLOUR = ("Q", "u", "d", "six")


def miss(count, ms, floor, thr, x0=12.0):
    for _ in range(6):
        big = 5.27e17 * sqrt(4 * pi / x0)
        r = rt.INV - rt.SM * log(big / rt.MZ) / 2 / pi - thr - rt.SUSY * log(big / ms) / 2 / pi
        col, up = [], []
        for t, n in count.items():
            if not n:
                continue
            b, low = rt.db(T[t]) / 2 / pi, floor if t in COLOUR else 1e3
            col += [b, b * 2 / 3]
            up += [n * log(big / max(low, ms)), n * max(0, log(max(low, ms) / low))]
        a = np.array(col).reshape(-1, 3).T
        g = np.c_[a, rt.K, -np.ones(3)], np.c_[-a, -rt.K, -np.ones(3)]
        n = a.shape[1]
        s = linprog(np.r_[np.zeros(n + 1), 1], np.vstack(g), np.r_[r, -r], bounds=[*((0, u) for u in up), (5, 25), (0, None)], method="highs")
        done = abs(s.x[n] - x0) < 0.01
        x0 = float(s.x[n])
        if done:
            break
    return float(s.x[-1]), x0


def bound(pairs, ms, thr, x=12.0):
    """Lower bound of the miss from the weights, triplets, sextets and Q as light as allowed (scalars included)."""
    big = 5.27e17 * sqrt(4 * pi / x)
    r = rt.INV - rt.SM * log(big / rt.MZ) / 2 / pi - thr - rt.SUSY * log(big / ms) / 2 / pi
    help_ = sum(n * max(0, LAM @ rt.db(T[t])) * log(big / 1e3) / 2 / pi for t, n in pairs.items())
    return float((LAM @ r - help_) / 8)


def chosen(pairs, ms, floor, thr, most):
    """{n: (least miss with n chosen copies, which)}."""
    out, ty = {}, list(pairs)
    for n in range(most + 1):
        best = (99, None)
        for c in itertools.product(*(range(min(n, pairs[t]) + 1) for t in ty)):
            if sum(c) == n:
                m, x = miss(dict(zip(ty, c, strict=True)), ms, floor, thr)
                best = min(best, (round(m, 3), {t: k for t, k in zip(ty, c, strict=True) if k}, round(x, 1)), key=lambda z: z[0])
        out[n] = best
        if best[0] <= 0.5:
            break
    return out


def main(thr, out):
    rows = {r["content row"]: np.array(r["Delta/k"]) * rt.K / 4 / pi for r in json.load(open(thr, encoding="utf8"))}
    res = {}
    for c, pairs in PAIRS.items():
        z = res[c] = {"pairs": pairs, "weights (2,3,-3) per pair": {t: round(float(LAM @ rt.db(T[t])), 3) for t in pairs},
                      "thresholds in 1/alpha": rows[c].round(3).tolist(), "shift of the weighted sum / 8": round(float(LAM @ rows[c] / 8), 3)}
        for tag, t in (("no thresholds", rt.NO_THRESHOLD), ("thresholds", rows[c])):
            z[tag] = {"lower bound at m_S = 1 TeV": round(bound(pairs, 1e3, t), 2)}
            for f in (2.5e3, 1e16):
                z[tag][f"every copy free, colour >= {f:.1e}"] = {f"{m:.0e}": round(miss(pairs, m, f, t)[0], 2)
                                                                   for m in (1e3, 3e3, 1e4, 1e5, 1e6, 1e8, 1e10, 1e12, 1e15)}
        for ms in (3e3, 1e6, 1e10):
            for f in (2.5e3, 1e16):
                z[f"chosen copies, thresholds, m_S = {ms:.0e}, colour >= {f:.1e}"] = chosen(pairs, ms, f, rows[c], 6)
        print(c, json.dumps(z, indent=1), flush=True)
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo, indent=1)
        fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
