# ruff: noqa: E501
r"""Forces of M13 at one loop when some pairs stay at the scale of the superpartners (mass from K) and the rest weighs between LOW and 1 string scale (task m13, question Q4).

The linear programme of wide2b_window.miss with a second set of pairs at m_S.  A lower bound of the miss, no thresholds: the masses are free, not those of a vacuum.
Run: python FILE OUT.json
"""

import json
import sys
from math import log, pi, sqrt

import a2cubed_rank_tests as rt
import numpy as np
from scipy.optimize import linprog
from wide2b_window import GRID

NAME = {"Q": (0, 1, 1, 1), "d": (1, 0, 0, 2), "L": (0, 0, 1, -3), "e": (0, 0, 0, 6), "W": (0, 0, 2, 0)}
M13 = {"Q": 2, "d": 6, "L": 4, "e": 5, "W": 1}
SETS = [{}, {"d": 1}, {"Q": 1}, {"L": 2}, {"L": 1, "e": 1}, {"L": 1, "W": 1}, {"e": 2}, {"e": 1, "W": 1}, {"d": 3, "e": 2},
        {"Q": 1, "d": 2, "L": 1}, {"Q": 1, "d": 2}, {"Q": 1, "e": 1}, {"d": 1, "e": 1}, {"W": 1, "d": 1, "e": 2}]  # the last five: matter parity only


def miss(light, low=0.01, ms=(1e3, 1e4), content=M13):
    b = {k: np.array(rt.db(NAME[k]), float) / 2 / pi for k in content}
    b = {k: v.reshape(-1) for k, v in b.items()}
    heavy = {k: n - light.get(k, 0) for k, n in content.items() if n > light.get(k, 0)}
    ts, best = list(heavy), (99.0,)
    lt = sum((n * b[k] for k, n in light.items()), np.zeros(3))
    for x0 in GRID:
        big = 5.27e17 * sqrt(4 * pi / x0)
        r = rt.INV - rt.SM * log(big / rt.MZ) / 2 / pi
        g = np.c_[np.array([b[t] for t in ts]).T, rt.SUSY / 2 / pi + lt, rt.K, np.zeros(3)]
        m = np.c_[np.zeros((3, len(ts) + 2)), np.ones(3)]
        s = linprog(np.r_[np.zeros(len(ts) + 2), 1], A_ub=np.r_[g - m, -g - m], b_ub=np.r_[r, -r], method="highs",
                    bounds=[(0, heavy[t] * log(1 / low)) for t in ts] + [(log(big / ms[1]), log(big / ms[0])), (x0 - 0.25, x0 + 0.25), (0, None)])
        if s.status == 0 and s.x[-1] < best[0] - 1e-9:
            best = float(s.x[-1]), float(s.x[-2]), float(big * np.exp(-s.x[len(ts)]))
    return best


if __name__ == "__main__":
    res = []
    for z in SETS:
        row = {"pairs at m_S": z}
        for low in (0.01, 1e-4, 1e-6):
            for name, ms in (("m_S 1 to 10 TeV", (1e3, 1e4)), ("m_S to 1e10 GeV", (1e3, 1e10))):
                a = miss(z, low, ms)
                row[f"miss, others above {low:g} M_s, {name}"] = [round(a[0], 2), *(float(f"{v:.2g}") for v in a[1:])]
        res.append(row)
        print(row, flush=True)
    json.dump(res, open(sys.argv[1], "w"), indent=0)
