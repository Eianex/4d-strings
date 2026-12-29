# ruff: noqa: E501, E741
r"""Forces when gauginos and higgsinos (m_f) are lighter than squarks and sleptons (m_S)  (task low-ky-2, step 3)

One loop, no thresholds.  Between m_f and m_S the light fields are those of the Standard Model, gluino, winos and higgsinos (one-loop change 2/3, 2, 2 of the three coefficients).  Extra pairs as in low_ky_orders.py (mass by order, size .56, factor FREE).
Run: python low_ky2_split.py ORDERS.json OUT.json
"""
import json
import sys

import low_ky_orders as LO
import m32_forces
import numpy as np
from scipy.optimize import brentq

_bare = m32_forces.bare
CASES = ((1e7, 1e7), (1e9, 1e9), (1e9, 1e6), (1e8, 3e3), (1e9, 3e3), (1e10, 3e3), (1e11, 3e3), (1e10, 1e6))


def bare(x, ms, mf):
    return _bare(x, ms) - np.array([2 / 3, 2., 2.]) * np.log(ms / mf) / 2 / np.pi


def miss(kY, O, ms, mf, free=10., s=.56):
    LO.bare = lambda x, m: bare(x, m, mf)
    try:
        return LO.miss(kY, O, s, ms, free)
    finally:
        LO.bare = _bare


if __name__ == "__main__":
    out = {"without pairs: k_Y, 1/alpha, gap A2 - A3": {}, "strings": []}
    for ms, mf in CASES:
        x = brentq(lambda x: bare(x, ms, mf)[1:].mean() - x, .5, 60)     # noqa: B023
        a = bare(x, ms, mf)
        out["without pairs: k_Y, 1/alpha, gap A2 - A3"][f"{ms:.0e}, {mf:.0e}"] = [round(float(z), 3) for z in (a[0] / x, x, a[1] - a[2])]
    print(out)
    D = json.load(open(sys.argv[1]))
    for r in [q for v in D.values() if isinstance(v, list) for q in v if isinstance(q, dict) and "orders" in q]:
        O = {}
        for k, n in r["orders"].items():
            nm, y = k.split()
            O[k] = (nm, float(y), [int(j) for j, c in n.items() for _ in range(c)])
        z = {"V": r["V"], "kY": r["kY"], "miss factor 10, 3": {f"{ms:.0e}, {mf:.0e}": [miss(r["kY"], O, ms, mf, f)[0] for f in (10., 3.)] for ms, mf in CASES}}
        out["strings"].append(z)
        print(r["V"], round(r["kY"], 3), z["miss factor 10, 3"], flush=True)
    json.dump(out, open(sys.argv[2], "w"), separators=(",", ":"))
