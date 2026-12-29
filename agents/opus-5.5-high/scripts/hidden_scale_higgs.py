# ruff: noqa: E501, E741
r"""Is m_S <= 5e11 GeV from the Higgs mass still true when extra pairs are lighter than m_S?  And which hidden groups would give a usable scale?  (task hidden-scale, step 3)

part 1.  Below m_S: Standard Model at two loops plus the fermions of the pairs lighter than m_S (one loop in the forces, 2/3 of the slope of the full pair).  The quartic runs, and at m_S it must be equal to
    (g2^2 + 3/5 g1^2) / 8 cos^2(2 beta)  for some tan beta >= 1: it must be between zero and the largest value (tree level, allowance 0.003 for the one-loop thresholds).
Points: (x, m_S) on the curve of the pure E6 with c = 1; pair masses from linear programmes with random costs (seed fixed, a bounded number) that join the forces within 0.3.
part 2.  For each Coxeter number C of a pure level-one group: m_S on the curve with c = 1 (and 0.01, 100) at every x where the pairs of M30 or M31 join the forces.
Run: python FILE GROUPS.json OUT.json
"""
import json
import sys
from math import log, log10, pi

import numpy as np
from e6_high_scale import L, sm_rhs, standard
from hidden_scale_window import HIGGS, INV, MSSM, MZ, SM, gravitino, miss, ms, slope, strings
from scipy.integrate import solve_ivp
from scipy.optimize import linprog

MT, MH, A3 = 172.60, 125.13, 0.1180


def draws(x, mS, levels, pairs, n, rng, low=1e3):
    """Lists of (slope, mass) of the pairs lighter than m_S at points that join the forces."""
    M = ms(x)
    r = INV - SM / 2 / pi * log(mS / MZ) - MSSM / 2 / pi * log(M / mS) - x * np.array(levels)
    top = log(M / mS)
    cap = top + 2 / 3 * log(mS / low)
    k = [q for q, m in pairs.items() for _ in range(int(m)) if np.abs(slope(q)).max() > 0]
    S = np.array([slope(q) / 2 / pi for q in k])
    out = []
    for _ in range(n):
        s = linprog(rng.normal(size=len(k)), A_ub=np.vstack([S.T, -S.T]), b_ub=np.r_[r + .3, .3 - r], bounds=[(0, cap)] * len(k), method="highs")
        if s.status:
            return out
        out.append([(q, slope(q), mS * np.exp(-1.5 * (v - top))) for q, v in zip(k, s.x, strict=True) if v > top + 1e-9])
    return out


def quartic(mS, light):
    """(lambda, largest supersymmetric value) at m_S."""
    z0 = standard(MT, MH, A3)(log(1e3))
    ev = [(m, b) for _, b, m in light]

    def rhs(t, z):
        d = np.array(sm_rhs(t, z))
        b = sum((2 / 3 * b for m, b in ev if log(m) < t), np.zeros(3))
        d[:3] += L * z[:3] ** 3 * b * np.array([3 / 5, 1, 1])
        return d
    s = solve_ivp(rhs, (log(1e3), log(mS)), z0, rtol=1e-7, atol=1e-9, max_step=0.5)
    if s.status or not np.isfinite(s.y[:, -1]).all() or s.y[:3, -1].max() > 3:
        return None
    z = s.y[:, -1]
    return float(z[4]), float((z[1] ** 2 + .6 * z[0] ** 2) / 8), int(sum(m < mS for m, _ in ev))


if __name__ == "__main__":
    st, res, rng = strings(json.load(open(sys.argv[1]))), {"note": __doc__, "higgs": {}, "groups": {}}, np.random.default_rng(0)
    for n in ("M30", "M31"):
        s, rows = st[n], []
        for x in (2, 4, 6, 7, 7.5):
            m = min(gravitino(x, 1, 12), ms(x))
            v = [(quartic(m, d), d) for d in draws(x, m, s["levels"], s["pairs"], 24, rng)]
            v = [(q, d) for q, d in v if q]
            ok = [(q, d) for q, d in v if -0.003 <= q[0] <= q[1] + 0.003]
            rows.append({"x": x, "log10 m_S": round(log10(m), 1), "points": len(v), "Higgs mass possible": len(ok), "lambda(m_S)": [round(min(q[0] for q, _ in v), 4), round(max(q[0] for q, _ in v), 4)] if v else None, "least number of pairs lighter than m_S": min((q[2] for q, _ in ok), default=None),
                         "example": [[a, float(f"{c:.1e}")] for a, _, c in ok[0][1]] if ok else None})
            print(n, rows[-1], flush=True)
        res["higgs"][n] = rows
        tab = {}
        for g in (0.3, 3.0):
            X = {lm: [x for x in np.arange(1, 17, .5) if miss(x, 10**lm, s["levels"], s["pairs"])[0] <= g] for lm in np.arange(4, 12, 1.0)}
            for C in (2, 3, 4, 5, 6, 8, 12):
                for c in (1e-2, 1, 1e2):
                    # on the curve: for each x, m_S = c m_3/2 must be a scale where x joins the forces and the Higgs window holds
                    h = [(x, log10(c * gravitino(x, 1, C))) for x in np.arange(1, 17, .5) if HIGGS[0] <= c * gravitino(x, 1, C) <= HIGGS[1]]
                    h = [(x, l) for x, l in h if x in X[min(X, key=lambda q: abs(q - l))]]
                    tab[f"C {C}, c {c:g}, forces within {g:g}"] = {"x": [float(h[0][0]), float(h[-1][0])], "log10 m_S": [round(h[-1][1], 1), round(h[0][1], 1)]} if h else None
        res["groups"][n] = tab
        print(n, json.dumps(tab), flush=True)
    json.dump(res, open(sys.argv[2], "w"), indent=0, default=float)
