# ruff: noqa: E501, E741
r"""Does the hidden group fix the scale of supersymmetry breaking m_S, and does that m_S fit?  (task hidden-scale, steps 2 and 3)

Coupling x = 1/alpha at level one at the string scale; visible levels (k_Y, k_2, k_3); M_s = 5.27e17 GeV sqrt(4 pi / x).
Condensate of a pure group (Coxeter number C, level k, P = product of its heavy masses to the power 2T/C):  m_3/2 = P C0 (C/2) exp(-2 pi k x / C) M_P / sqrt(x / 2 pi), C0 as in hidden_condense_min (order of magnitude).
m_S = c m_3/2.  c is NOT known; it runs over 1e-2 (loop suppressed superpartners) to 1e2 (F of the dilaton, or a constant in W that stops it: 4 pi k x / C).
Forces: one loop.  Standard Model below m_S, supersymmetric content above; every extra pair has a free mass between 1 TeV and M_s; a pair lighter than m_S counts 2/3 below m_S (only its fermions).
So the test is necessary: "no" holds for every choice of the pair masses, "yes" only says that some choice exists.  Least largest error of the three 1/alpha by a linear programme.  Allowed 0.3, and 1 and 3 as a margin for string thresholds, not computed.
Higgs: m_S with quartic(m_S) equal to the supersymmetric boundary for some tan beta (high_scale_higgs, one sigma, any stop mixing): 2e3 to 5e11 GeV.
Run: python FILE GROUPS.json OUT.json
"""
import json
import sys
from math import exp, log, log10, pi, sqrt

import numpy as np
from asym_planes2_forces import shifts
from hidden_condense_min import C0, MP
from high_scale_higgs import band, tan_range
from scipy.optimize import linprog

MZ = 91.19
INV, SM, MSSM = np.array([98.36, 29.57, 8.47]), np.array([41 / 6, -19 / 6, -7.0]), np.array([11.0, 1.0, -3.0])   # Y, 2, 3
KIND = {"Q": ("(3,2)", 1), "u": ("(3b,1)", -4), "d": ("(3b,1)", 2), "L": ("(1,2)", -3), "e": ("(1,1)", 6), "X": ("(3,2)", -5)}
SPECIAL = {"8": np.array([0, 0, 3.0]), "W": np.array([0, 2.0, 0])}
CMIN, CMAX = 1e-2, 1e2
HIGGS = (2e3, 5.2e11)


def slope(kind):
    if kind in SPECIAL:
        return SPECIAL[kind]
    rep, y = KIND[kind] if kind in KIND else kind.split(" ")
    return 2 * shifts(f"{rep} {y}")


def ms(x):
    return 5.27e17 * sqrt(4 * pi / x)


def gravitino(x, k, C, P=1.0):
    return P * C0 * C / 2 * exp(-2 * pi * k * x / C) / sqrt(x / 2 / pi) * MP


def miss(x, mS, levels, pairs, low=1e3, floor=None):
    """(least largest error, {kind: mean mass in GeV}) with free pair masses; floor: least mass in units of M_s."""
    M = ms(x)
    mS = min(mS, M)
    r = INV - SM / 2 / pi * log(mS / MZ) - MSSM / 2 / pi * log(M / mS) - x * np.array(levels)
    a = max(low, floor * M if floor else 0)
    cap = log(M / a) if a >= mS else log(M / mS) + 2 / 3 * log(mS / a)
    k = [q for q, n in pairs.items() if n and np.abs(slope(q)).max() > 0]
    S = np.array([slope(q) / 2 / pi for q in k]).reshape(-1, 3)
    n = len(k)
    s = linprog(np.r_[np.full(n, 1e-6), 1], A_ub=np.c_[np.vstack([S.T, -S.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[(0, pairs[q] * cap) for q in k] + [(0, None)], method="highs")
    return float(s.x[-1]), {q: round(float(v / cap), 2) for q, v in zip(k, s.x, strict=False) if v > 1e-6}


XS = np.round(np.arange(1, 30.01, 0.25), 2)


def study(s, higgs=True):
    lv, pr, C, k, P = s["levels"], s["pairs"], s["C"], s["level"], s["P"]
    out = {**{a: b for a, b in s.items() if a != "pairs"}, "pairs": pr, "decades of m_3/2 per unit of x": round(2 * pi * k / C / log(10), 2)}
    # 1. without the condensate: which (x, m_S) join the forces
    win = {}
    for e in (0.3, 1.0, 3.0):
        win[e] = []
    for lm in np.arange(3.5, 17.6, 0.5):
        v = [(miss(x, 10**lm, lv, pr)[0], x) for x in XS if ms(x) >= 10**lm]
        for e, w in win.items():
            g = [x for m, x in v if m <= e]
            if g:
                w.append((float(lm), min(g), max(g)))
    out["m_S and x that join the forces, pair masses free"] = {str(e): {"log10 m_S": [w[0][0], w[-1][0]], "x": [min(z[1] for z in w), max(z[2] for z in w)]} if w else None for e, w in win.items()}
    out["least miss with every pair at M_s"] = min((round(miss(x, 10**lm, lv, {})[0], 1), float(lm), float(x)) for lm in np.arange(3.5, 17.6, 0.5) for x in XS if ms(x) >= 10**lm)
    # 2. on the curve
    rows = []
    for x in XS:
        for lc in np.arange(log10(CMIN), log10(CMAX) + .01, 0.5):
            m = min(10**lc * gravitino(x, k, C, P), ms(x))
            rows.append((x, lc, m, miss(x, m, lv, pr)[0] if m > MZ * 10 else 99.0))
    for name, sel in (("c = 1", lambda l: abs(l) < 1e-9), ("c from 0.01 to 100", lambda l: True)):  # noqa: E741
        o = {}
        for e in (0.3, 1.0, 3.0):
            g = [r for r in rows if sel(r[1]) and r[3] <= e]
            o[f"forces within {e:g}"] = {"x": [float(min(r[0] for r in g)), float(max(r[0] for r in g))], "log10 m_S": [round(log10(min(r[2] for r in g)), 1), round(log10(max(r[2] for r in g)), 1)]} if g else None
            h = [r for r in g if HIGGS[0] <= r[2] <= HIGGS[1]]
            o[f"and Higgs, {e:g}"] = {"x": [float(min(r[0] for r in h)), float(max(r[0] for r in h))], "log10 c": [float(min(r[1] for r in h)), float(max(r[1] for r in h))], "log10 m_S": [round(log10(min(r[2] for r in h)), 1), round(log10(max(r[2] for r in h)), 1)]} if h else None
        q = [r for r in rows if sel(r[1]) and HIGGS[0] <= r[2] <= HIGGS[1]]
        b = min(q, key=lambda r: r[3]) if q else None
        o["least miss of the forces inside the Higgs window"] = {"miss": round(b[3], 2), "x": float(b[0]), "log10 c": float(b[1]), "log10 m_S": round(log10(b[2]), 1)} if b else None
        b = min((r for r in rows if sel(r[1])), key=lambda r: r[3])
        o["least miss of the forces anywhere on the curve"] = {"miss": round(b[3], 2), "x": float(b[0]), "log10 m_S": round(log10(b[2]), 1)}
        out[name] = o
    # 3. how many orders c must fall to bring m_S down to the Higgs limit where the forces still join
    t = [log10(HIGGS[1] / gravitino(x, k, C, P)) for x in XS if miss(x, HIGGS[1], lv, pr)[0] <= 0.3]
    out["log10 of m_S(Higgs limit 5e11) / m_3/2, at the x that join the forces there"] = [round(min(t), 1), round(max(t), 1)] if t else None
    t = [log10(HIGGS[1] / gravitino(x, k, C, P)) for x in XS if miss(x, HIGGS[1], lv, pr)[0] <= 1]
    out["the same, forces within 1"] = [round(min(t), 1), round(max(t), 1)] if t else None
    return out


def strings(groups):
    res = {}
    for n in ("M30", "M31"):
        p = next(r for r in groups[n]["kept"] if not r["kept besides E6"])["Standard Model pairs: name, 6Y, number, never massive"]
        pairs = {f"{a.replace('(3,1)', '(3,1)')} {y:g}": c for a, y, c, _ in p}
        res[n] = {"group": "E6", "C": 12, "level": 1, "P": 1.0, "levels": (3, 1, 1), "pairs": pairs}
    d = json.load(open("../data/high_scale_forces.json"))["named"]
    res["M2"] = {"group": "SU(2), only without matter parity", "C": 2, "level": 1, "P": 0.2**0.5, "levels": (10 / 3, 2, 2), "pairs": d["M2"]["pairs"]}
    res["M6, SU(2) level 1"] = {"group": "SU(2) level 1, if it survived", "C": 2, "level": 1, "P": 1.0, "levels": (10 / 3, 2, 2), "pairs": d["M6"]["pairs"]}
    res["M6, SU(2) level 2"] = {"group": "SU(2) level 2, if it survived", "C": 2, "level": 2, "P": 1.0, "levels": (10 / 3, 2, 2), "pairs": d["M6"]["pairs"]}
    res["56"] = {"group": "SU(3)", "C": 3, "level": 1, "P": 0.12 ** (2 / 3), "levels": (5, 3, 3), "pairs": {"Q": 9, "u": 9, "e": 9, "d": 21, "L": 20, "8": 3, "W": 3, "X": 2}}
    return res


if __name__ == "__main__":
    out = {"note": __doc__}
    for n, s in strings(json.load(open(sys.argv[1]))).items():
        out[n] = study(s)
        print(n, json.dumps({k: v for k, v in out[n].items() if k != "note"}, indent=0), flush=True)
    out["tan beta at m_S"] = {f"1e{e:g}": tan_range(10**e) for e in (6, 7, 8, 9, 10, 11, 11.5)}
    out["m_S at tan beta 1, one sigma and mixing; two sigma"] = [band(1.0), band(1.0, 2.0)]
    json.dump(out, open(sys.argv[2], "w"), indent=0, default=float)
