# ruff: noqa: E501
r"""Forces and families together with one number (task relations-4, part 3): every vev of the size eps, so that a mass or Yukawa of degree k is eps^k, k from relations4_minors.py.

For every content and character: the least error of the three forces over eps, with 1/alpha >= 4 and superpartners at 1 to 10 TeV; the size of the Yukawa eigenvalues at that eps; the errors for eps where the second up quark is 0.001 to 0.01.
eps includes the growth of the coefficients (g Lambda about 2.5 per field).  No coefficient is drawn: sizes are orders of magnitude.
Run: python FILE MINORS.jsonl OUT.json
"""

import json
import sys
from math import log, pi, sqrt

import numpy as np
from relations3_forces import INV, LEVEL, MZ, SM, SUSY
from relations4_forces import B


def error(deg, light, eps):
    """(least largest error, 1/alpha, m_S)"""
    best = (99, 0, 0)
    for x in np.arange(4, 15, 0.1):
        big = 5.27e17 * sqrt(4 * pi / x)
        for ms in (1e3, 3e3, 1e4):
            r = INV - SM * log(big / MZ) / 2 / pi - SUSY * log(big / ms) / 2 / pi - x * LEVEL - sum((n * B[k] * log(big / ms) for k, n in light.items()), np.zeros(3)) - sum((B[k] * t * log(1 / eps) for k, t in deg.items()), np.zeros(3))
            best = min(best, (float(np.abs(r).max()), round(float(x), 1), ms))
    return best


def main(minors, out):
    res = {}
    for o in map(json.loads, open(minors)):
        if o["choice"] not in ("class 0", "stored set, degrees") or any(o[s]["eigenvalues"][0] is None for s in ("up", "down", "lepton")):
            continue
        light = o.get("light", {"Q": 1})
        deg = {k: v[1] for k, v in o["masses by kind"].items() if v[1]}
        tab = [(error(deg, light, e), e) for e in np.geomspace(0.005, 0.9, 60)]
        (m, x, ms), e = min(tab)
        ok = [round(float(e), 3) for t, e in tab if t[0] <= 0.5]
        y = {s: [None if d is None else float(f"{e**d:.1e}") for d in o[s]["eigenvalues"]] for s in ("up", "down", "lepton")}
        r = {"key": o["key"], "choice": o["choice"], "light": light, "vevs": o["vevs"], "free - F": o.get("free - F"), "degrees of the masses": deg, "degrees of the Yukawas": {s: o[s]["eigenvalues"] for s in ("up", "down", "lepton")},
             "least error": round(m, 2), "eps": round(float(e), 3), "1/alpha": x, "m_S": ms, "eps with error below 0.5": [min(ok), max(ok)] if ok else None, "Yukawas there": y}
        res.setdefault(json.dumps([r["key"], light, r["choice"], deg, r["degrees of the Yukawas"]]), r)
    res = sorted(res.values(), key=lambda r: r["least error"])
    for r in res:
        print(r["key"], r["choice"][:7], r["light"], r["vevs"], r["free - F"], r["degrees of the masses"], "| miss", r["least error"], "eps", r["eps"], "x", r["1/alpha"], r["eps with error below 0.5"], r["Yukawas there"])
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
