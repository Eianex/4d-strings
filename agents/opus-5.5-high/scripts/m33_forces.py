# ruff: noqa: E501, E741
"""Forces of M33 with every extra pair, the two coloured pairs of hypercharge 1/6 included: where they meet and how light the pairs have to be  (task m33-base)

One loop, no string thresholds, every pair between m_S and the string scale; miss = largest error in 1/alpha (limit 0.5).  Same method as m32_forces.py.
Run: python m33_forces.py [OUT.json]
"""
import json
import sys

import numpy as np
from m32_forces import KIND, bare, heaviest, miss, top
from scipy.optimize import linprog

KIND |= {"3(1/6)": (2 * 3 / 36, 0, 1), "2(0)": (0, 1, 0)}                # (Y^2, weak, colour) of one pair, as in m32_forces
N = {"d": 3, "3(1/6)": 2, "H": 4, "2(0)": 8, "3/6": 32}
KY = 5 / 3


def heavy(ms, kinds, err=.5):
    """Largest common geometric mean mass (GeV) of the pairs of these kinds together, and 1/alpha there."""
    M, c = np.array([KIND[k] for k in N]), np.array(list(N.values()), float)
    j = np.isin(list(N), kinds)
    best = (0., 0.)
    for x in np.arange(1, 40, .25):
        T, r = np.log(top(x) / ms) / 2 / np.pi, bare(x, ms) - x * np.array([KY, 1, 1])
        z = linprog(j.astype(float), A_ub=np.vstack([M.T, -M.T]), b_ub=np.r_[r + err, -r + err], bounds=[(0, a * T) for a in c])
        if z.status == 0:
            best = max(best, (float(top(x) * np.exp(-2 * np.pi * z.fun / c[j].sum())), float(x)))
    return best


if __name__ == "__main__":
    out = {}
    for ms in (3e3, 1e9, 1e10, 1e11, 5e11):
        m = miss(N, KY, ms)
        xs = [float(x) for x in np.arange(1, 40, .5) if miss(N, KY, ms, [x])[0] < .5]
        r = {"least miss": m[0], "1/alpha allowed": [min(xs), max(xs)] if xs else None}
        if xs:
            r |= {"largest mean mass of the five coloured pairs (GeV), 1/alpha": heavy(ms, ["d", "3(1/6)"]), "d pairs alone": heaviest(N, KY, ms, "d"), "3(1/6) alone": heaviest(N, KY, ms, "3(1/6)")}
        out[f"{ms:.0e}"] = r
        print(f"{ms:.0e}", r)
    if len(sys.argv) > 1:
        json.dump(out, open(sys.argv[1], "w"), indent=0)
