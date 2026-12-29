# ruff: noqa: E501, E741
r"""Do the three forces meet with superpartners at m_S = 1e9 to 5e11 GeV, for any masses of the extra pairs?  (task sixth-lattices, step 3; test asked by m32-vacuum)

One loop, no string thresholds, one free mass between m_S and the string scale for every extra pair, miss = largest error in 1/alpha; the forces meet when miss < 0.5 (the limit of m32_forces.py).
Input: rows of sixth_lattices_tests.py (key 'pairs').  Only strings with D = 0 and every extra pair massive.
Run: python FILE TESTS.json OUT.json
"""
import json
import sys

import numpy as np
from sixth_susy_vacuum import forces

MS = (3e3, 1e9, 1e10, 1e11, 5e11)


def misses(kY, pairs, grid=None):
    p = [(*x[:3], 0) for x in pairs]
    return [round(forces(kY, p, susy=s, err=.5, grid=np.arange(1, 30, .5) if grid is None else grid)["least error"][0], 2) for s in MS]


def largest(kY, pairs):
    """log10 of the largest m_S with miss < 0.5."""
    p, lo, hi = [(*x[:3], 0) for x in pairs], 2., 14.
    f = lambda x: forces(kY, p, susy=10**x, err=.5, grid=np.arange(1, 30, .5))["least error"][0] < .5  # noqa: E731
    if not f(lo):
        return None
    while hi - lo > .06:
        m = (lo + hi) / 2
        lo, hi = (m, hi) if f(m) else (lo, m)
    return round(lo, 2)


if __name__ == "__main__":
    res = []
    D = json.load(open(sys.argv[1]))
    for i, o in enumerate(D):
        if not o.get("D = 0") or o["never massive"]:
            continue
        m = misses(o["kY"], o["pairs"])
        o["index"], o["misses"] = i, m
        res.append(o)
        json.dump(res, open(sys.argv[2], "w")) if len(res) % 50 == 0 else None
    json.dump(res, open(sys.argv[2], "w"))
    print(sys.argv[1], "strings", len(D), "D = 0 and pairs massive", len(res), "miss < 0.5 at m_S =", {f"{s:.0e}": sum(o["misses"][k] < .5 for o in res) for k, s in enumerate(MS)})
    for o in sorted(res, key=lambda o: o["misses"][1]):
        if o["misses"][1] < .5:
            print(o["index"], o["V"], round(o["kY"], 3), {k: o[k] for k in ("Qb", "xu", "xd", "xe", "L", "Hu", "up", "down", "lep")}, o["misses"], o["hidden"])
