# ruff: noqa: E501
r"""Least largest error of 1/alpha at every exact zero found (x and m_S free up to 1e10 GeV), next to the lives of the proton (task m16).
Run: python FILE OUT.json JOINT.json ...
"""

import json
import sys

import a2cubed_rank_tests as rt
import numpy as np
from m16_point import LIMIT, B
from m16_window import lacks
from scipy.optimize import linprog


def least(ms):
    s = sum((B[k] * -np.log(min(w, 1)) for k, v in ms.items() for w in v), np.zeros(3))
    su, best = rt.SUSY / 2 / np.pi + B["Q"], (99.0,)
    for x in np.arange(2, 16.01, 0.05):                                      # for each x a linear programme in ln m_S
        big = np.log(5.27e17 * np.sqrt(4 * np.pi / x))
        r = rt.INV - rt.SM * (big - np.log(rt.MZ)) / 2 / np.pi - su * big - x * rt.K - s
        p = linprog([0, 1], A_ub=np.r_[np.c_[su, -np.ones(3)], np.c_[-su, -np.ones(3)]], b_ub=np.r_[-r, r], bounds=[(np.log(3e3), np.log(1e10)), (0, None)])
        if p.status == 0 and p.fun < best[0]:
            best = float(p.fun), float(x), float(np.exp(p.x[0]))
    return best


def two_scales(ms, x=7.0):
    """log10 of m_S and of the mass of the extra Q pair, and x, if both scales are free: three equations, three unknowns."""
    s = sum((B[k] * -np.log(min(w, 1)) for k, v in ms.items() for w in v), np.zeros(3))
    su = rt.SUSY / 2 / np.pi
    for _ in range(80):
        big = np.log(5.27e17 * np.sqrt(4 * np.pi / x))
        r = rt.INV - rt.SM * (big - np.log(rt.MZ)) / 2 / np.pi - (su + B["Q"]) * big - s
        t, q, new = np.linalg.solve(np.c_[su, B["Q"], -rt.K], -r)
        x = (x + min(max(new, 1), 25)) / 2
    return [round(float(v), 1) for v in (t / np.log(10), q / np.log(10), new)]


def main(out, *files):
    res = []
    for f in files:
        q = json.load(open(f))
        for o in q["points"]:
            if "report" not in o or not o["zero"] or o["F and D"] > 1e-9:
                continue
            a, (m, x, s) = lacks(o), least(o["report"]["masses"])
            r = {"key": q["key"], "orbit": q["orbit"], "degree": q["degree"], "seed": q["seed"], "start": o["start"], "least largest error": round(m, 2), "x": round(x, 2), "m_S": float(f"{s:.1e}"), "log10 life / limit": {f"{c}: {k}": round(float(np.log10(y / LIMIT[k])), 1) for c, v in o["report"]["proton"].items() for k, y in v["years"].items()},
                 "two free scales: log10 m_S, log10 m_Q, x": two_scales(o["report"]["masses"]), "S_d lacks - proton allows": round(a["S_d lacks"] - a["proton allows"], 1), "yukawas": o["report"]["yukawas"], "masses": o["report"]["masses"], "largest vev": a["largest vev"]}
            res.append(r)
            print({k: v for k, v in r.items() if k != "masses"}, flush=True)
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
