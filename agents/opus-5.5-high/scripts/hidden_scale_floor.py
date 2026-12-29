# ruff: noqa: E501, E741
r"""On the curve m_S = c m_3/2(x): how light must the extra pairs be?  (task hidden-scale, step 3)

floors   least miss of the forces on the curve when no pair may be lighter than 1e-2, 1e-3, 1e-4 of M_s;
least    M30: largest value of the least pair mass, and least number of pairs whose fermions stay below m_S (integer programme), at the x where the forces join within 0.3 and c = 1, 0.1, 0.01;
bound    M30, M31 without any pair mass: the hypercharge alone. Every pair lowers 1/alpha_Y, so k_Y x <= 1/alpha_Y(M_s) of the Standard Model and its partners: least m_3/2 of the E6.
Run: python FILE GROUPS.json OUT.json
"""
import json
import sys
from math import log, log10, pi

import numpy as np
from hidden_scale_window import INV, MSSM, MZ, SM, gravitino, miss, ms, slope, strings
from scipy.optimize import Bounds, LinearConstraint, milp

if __name__ == "__main__":
    st = strings(json.load(open(sys.argv[1])))
    res = {"note": __doc__, "floors": {}, "least": [], "bound": {}}
    for n, s in st.items():
        res["floors"][n] = {}
        for c in (0.01, 1.0, 100.0):
            for f in (1e-2, 1e-3, 1e-4):
                v = []
                for x in np.arange(1, 25, 0.5):
                    m = min(c * gravitino(x, s["level"], s["C"], s["P"]), ms(x))
                    if m > 1e3:
                        v.append((round(miss(x, m, s["levels"], s["pairs"], floor=f)[0], 2), float(x), round(log10(m), 1)))
                res["floors"][n][f"c {c:g}, floor {f:g}: miss, x, log10 m_S"] = min(v)
        print(n, res["floors"][n], flush=True)
    s = st["M30"]
    for c in (1.0, 0.1, 0.01):
        for x in np.arange(1, 13, 0.5):
            M = ms(x)
            m = min(c * gravitino(x, 1, 12), M)
            if miss(x, m, s["levels"], s["pairs"])[0] > .3:
                continue
            lo, hi = 3.0, log10(M)
            for _ in range(25):
                q = (lo + hi) / 2
                lo, hi = (q, hi) if miss(x, m, s["levels"], s["pairs"], low=10**q)[0] <= .3 else (lo, q)
            K = [k for k, v in s["pairs"].items() if np.abs(slope(k)).max() > 0]
            S, N = np.array([slope(k) / 2 / pi for k in K]), np.array([s["pairs"][k] for k in K])
            r = INV - SM / 2 / pi * log(m / MZ) - MSSM / 2 / pi * log(M / m) - x * np.array(s["levels"])
            top, extra, k = log(M / m), 2 / 3 * log(m / 1e3), len(K)
            z = milp(np.r_[np.zeros(k), np.ones(k)], constraints=[LinearConstraint(np.c_[S.T, 0 * S.T], r - .3, r + .3), LinearConstraint(np.c_[np.eye(k), -extra * np.eye(k)], -np.inf, N * top)], integrality=np.r_[np.zeros(k), np.ones(k)], bounds=Bounds(0, np.r_[N * (top + extra), N]))
            res["least"].append({"c": c, "x": float(x), "log10 m_S": round(log10(m), 1), "log10 of the largest least pair mass": round(lo, 1), "least number of pairs lighter than m_S": int(round(z.fun)) if z.x is not None else None})
            print(res["least"][-1], flush=True)
    for k in (3.0, 11 / 3, 5 / 3):
        t = []
        for x in np.arange(1, 40, 0.05):
            for l in np.arange(3, 18, .25):
                if 10**l <= ms(x) and INV[0] - SM[0] / 2 / pi * log(10**l / MZ) - MSSM[0] / 2 / pi * log(ms(x) / 10**l) >= k * x:
                    t.append((float(x), float(l)))
        x = max(t)[0]
        res["bound"][f"k_Y {k:.3g}"] = {"largest x": round(x, 2), "least log10 m_3/2 of a pure E6 at level one": round(log10(gravitino(x, 1, 12)), 1)}
    print(res["bound"])
    json.dump(res, open(sys.argv[2], "w"), indent=0, default=float)
