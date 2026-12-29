# ruff: noqa: E501, E741
r"""How much the answers of relations16_window.py depend on the error allowed (0.3, 1, 2 in 1/alpha) and on the mass of what stays massless in c 5  (task relations-16)

Run: python relations16_margin.py SCAN2.json WINDOW.json OUT.json
"""
import json
import sys

import numpy as np
import relations16_window as W
from asym_planes2_forces import ALPHA, B, shifts
from scipy.optimize import linprog

GRID = np.round(np.arange(1, 40.05, .2), 1)


def lightest(kY, P, heavy, err, start=91.19, light=None):
    """Largest mass of the lightest free d pair (GeV) over 1/alpha; superpartners at `start`; pairs that never have a mass sit at `light` GeV."""
    best = None
    for x in GRID:
        g = (4 * np.pi / x)**.5
        t = np.log(W.MS * g / 91.19) / 2 / np.pi
        ts = np.log(start / 91.19) / 2 / np.pi
        rhs = np.array(ALPHA) - ts * np.array([7, -19 / 6, -7]) - (t - ts) * np.array(B) - x * np.array([kY, 1, 1])
        S, bnd, c, nd, hd = [], [], [], 0, 0.
        for a, b, n, m in P:
            s = shifts(a) + shifts(b)
            if not np.abs(s).max():
                continue
            h, X = heavy.get(a, heavy.get(b, (0, 1.)))
            low = max(0., np.log(W.MS * g / (g**2 * X**.5 / (2 * np.pi) * W.MP / 2)) / 2 / np.pi)
            m = m if light and a.strip("~") in W.SM else 0
            top = t - ts
            lo = m * max(0., np.log(W.MS * g / light) / 2 / np.pi) if m else 0.
            S.append(s)
            bnd.append((lo, max(lo, max(m, n - h) * top + min(h, n - m) * min(top, low))))
            c.append(1. if a.strip("~") == "d" else 0.)
            if c[-1]:
                nd, hd = n - h, h * low
        M = np.array(S)
        r = linprog(c, A_ub=np.vstack([M.T, -M.T]), b_ub=np.r_[rhs + err, -rhs + err], bounds=bnd)
        if r.status == 0:
            v = W.MS * g * np.exp(-2 * np.pi * max(0., r.fun - hd) / nd) if nd else 1.
            best = max(best or (0, 0), (float(v), float(x)))
    return best


if __name__ == "__main__":
    out = []
    for z in json.loads(open(sys.argv[2]).read()):
        if z["forces, free masses"]["least error"] > .3 or not z["all"]:
            continue
        P = [(*k.split(" | "), *v) for k, v in z["pairs (n, never massive)"].items()]
        line = {k: z[k] for k in ("case", "kind", "kY", "confining")}
        five = any(p[3] for p in P if p[0].strip("~") in W.SM)
        for err in (.3, 1., 2.):
            for start in (91.19, 3000.):
                line[f"error {err}, superpartners {start:.0f} GeV"] = lightest(z["kY"], P, z["heavy"], err, start, light=1000. if five else None)
        if five:
            line["least common mass (GeV) of the never massive pairs with whole charge, error 0.3"] = next((float(m) for m in np.logspace(3, 18, 61) if lightest(z["kY"], P, z["heavy"], .3, light=m)), None)
        out.append(line)
        print(line, flush=True)
    json.dump(out, open(sys.argv[3], "w"))
