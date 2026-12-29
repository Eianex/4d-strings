# ruff: noqa: E501, E741
r"""String 56: the six points with F = D = 0 of su5su2b, now with m_S given by the hidden SU(3) of level one instead of chosen  (task hidden-scale, step 3)

Hidden matter: two pairs 3 + 3bar without visible charge; both get the mass E1 E6 (two values, su5su2_orders.allowed), 0.346 x 0.35 of the string scale at the six points, coefficient of order one assumed.
P = (m1 m2)^(1/3).  Then m_S = c m_3/2(x) and every other mass is the one stored at the point; nothing is chosen except c and the last octet and weak triplet (first mass with ten values): put at m_S (mass from K), or free.
x is the value that makes the three forces closest to (5, 3, 3) x (least largest error, one loop, no string thresholds).
Run: python FILE OUT.json
"""
import json
import sys
from math import log, log10, pi

import numpy as np
from hidden_scale_window import INV, MSSM, MZ, SM, gravitino, ms, slope

LEVELS, KEYS = np.array([5.0, 3, 3]), {"doublets": "L", "triplets": "d", "Q": "Q", "u": "u", "e": "e"}
X, P = np.arange(0.3, 14, 0.02), 0.121 ** (2 / 3)


def spectrum(p):
    out = [(slope(KEYS[k]), v) for k in KEYS for v in sorted(p[k])[1 if k == "doublets" else 0:]]
    a = p["24"]
    return out + [(2 * slope("8"), a["octet"]), (2 * slope("W"), a["triplet"]), (2 * slope("X"), a["X"])]


def weight(m, M, mS):
    """Logarithm that a supersymmetric pair of mass m adds; below m_S only its fermions, 2/3."""
    m = np.clip(m, MZ, M)
    return np.where(m >= mS, np.log(M / m), log(M / mS) + 2 / 3 * np.log(mS / m))


def best(sp, c, free=False, mS=None):
    """(least largest error of the three 1/alpha - level x, x, log10 m_S, log10 mass of the last octet)."""
    fix, out, B, v = mS, (99,), np.array([b for b, _ in sp]), np.array([m for _, m in sp])
    for x in X:
        mS, M = fix or c * gravitino(x, 1, 3, P), ms(x)
        if not 3e2 < mS < M:
            continue
        r = INV - SM / 2 / pi * log(mS / MZ) - MSSM / 2 / pi * log(M / mS) - LEVELS * x - weight(v * M, M, mS) @ B / 2 / pi
        m = np.geomspace(1e3, M, 80) if free else np.array([mS])
        e = np.abs(r - np.outer(weight(m, M, mS), slope("8") + slope("W")) / 2 / pi).max(1)
        i = int(e.argmin())
        if e[i] < out[0]:
            out = (round(float(e[i]), 2), round(float(x), 2), round(log10(mS), 1), round(log10(m[i]), 1))
    return out


if __name__ == "__main__":
    res = {"note": __doc__, "points": []}
    for p in json.load(open("../data/su5su2b_points.json"))["points"]:
        if p["doublets"][0] > 1e-9:                                     # the false root of su5su2b
            continue
        s = spectrum(p)
        row = {"seed": p["seed"], "columns": "miss in 1/alpha, x, log10 m_S, log10 mass of the last octet"}
        for c in (0.01, 0.1, 1.0, 10.0, 100.0):
            row[f"c = {c:g}, last octet at m_S"] = best(s, c)
        for c in (0.1, 1.0, 10.0):
            row[f"c = {c:g}, last octet free"] = best(s, c, True)
        row["m_S chosen freely, last octet at m_S"] = min(best(s, 1.0, mS=10**l) for l in np.arange(3, 14, 0.25))
        row["control: m_S = 3 TeV, last octet free"] = best(s, 1.0, True, mS=3e3)
        res["points"].append(row)
        print(row, flush=True)
    json.dump(res, open(sys.argv[1], "w"), indent=0)
