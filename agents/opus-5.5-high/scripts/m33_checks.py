# ruff: noqa: E501, E741
"""Facts of M33 used in the report: exact four-field coefficients, equal pairs of masses, values forced by D = 0, forces with the forced masses  (task m33-base)

Run: python m33_checks.py [OUT.json]      (one minute)
"""
import itertools
import json
import sys

import numpy as np
from m30_fine import FineQ
from m32_forces import KIND, bare, top
from m33_forces import KY
from m33_orders import Setting, Terms
from scipy.optimize import linprog


def forced(S, E, off=()):
    """Least X_i of every field compatible with D = 0 (only the non-zero ones), and least sum; None: no solution."""
    s, A = S.s, S.s.P.sum(0)
    E = [i for i in E if i not in off]
    w = np.linalg.svd(np.vstack([s.P[S.fields("N")], A]), full_matrices=False)
    B = w[2][w[1] > 1e-6]
    q, b = (s.P[E] @ B.T).T, -B @ A / 12
    f = lambda c: linprog(c, A_eq=q, b_eq=b)                            # noqa: E731
    r = f(np.ones(len(E)))
    if r.status:
        return None
    return {"least sum": round(r.fun, 3), "least X": {E[k]: round(x, 3) for k in range(len(E)) if (x := f(np.eye(len(E))[k]).fun) > 1e-6}}


def forces_with(ms, x59=3., x68=4.):
    """Least miss when two of the three d pairs have at least the mass 0.317 g^2 sqrt(X59 X68) x 1.94e17 g GeV; all other pairs free."""
    n = [("d", 1), ("d", 2), ("3(1/6)", 2), ("H", 4), ("2(0)", 8), ("3/6", 32)]
    M, c, b = np.array([KIND[k] for k, _ in n]), np.array([a for _, a in n], float), (9e9,)
    for x in np.arange(1, 40, .25):
        g = (4 * np.pi / x)**.5
        m2 = g**3 * .317 * (x59 * x68)**.5 * 1.94e17
        ub = c * np.log(top(x) / ms) / 2 / np.pi
        ub[1] = 2 * max(0, np.log(top(x) / m2) / 2 / np.pi)
        r = bare(x, ms) - x * np.array([KY, 1, 1])
        z = linprog(np.r_[np.zeros(6), 1], A_ub=np.c_[np.vstack([M.T, -M.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[(0, u) for u in ub] + [(0, None)])
        b = min(b, (float(z.fun), float(x), float(m2)))
    return b


if __name__ == "__main__":
    S = Setting("M33")
    s, out = S.s, {}
    FineQ.M, FineQ.perm = S.M, S.perm
    Q = FineQ(s)
    T = Terms(S, S.fields("N"), 2)
    sp = {k: S.fields(k) for k in ("Q", "Qd", "u", "d", "e", "L", "Hu", "Hd", "~d")}
    size = lambda f: round(abs(Q.lam(*f)[0]), 3)                         # noqa: E731
    one = {}
    for nm, k in (("up", ("Q", "u", "Hu")), ("down", ("Qd", "d", "Hd")), ("lepton", ("L", "e", "Hd"))):
        one[nm] = [[*f, *m, size((*f, *m))] for f in itertools.product(*(sp[x] for x in k)) for m in T.coupled(f, 1, False, 1).get(1, [])]
    out["masses with one value: fields, value, |coefficient|"] = one
    out["Higgs masses with two values"] = [[a, b, *m, size((a, b, *m))] for a in sp["Hu"] for b in sp["Hd"] for m in T.coupled((a, b)).get(2, [])]
    out["d pairs with two values"] = [[a, b, *m, size((a, b, *m))] for a in sp["d"] for b in sp["~d"] for m in T.coupled((a, b)).get(2, [])]
    E60, E80 = S.neutral(), S.neutral(keep={"none": np.zeros((1, S.w))})
    out["trace of the charges, |A|^2"] = float(s.P.sum(0) @ s.P.sum(0))
    out["forced by D = 0, SU(2)^4 whole"] = forced(S, E60)
    out["same without 59"], out["same without 94"] = forced(S, E60, (59,)), forced(S, E60, (94,))
    out["forced by D = 0, SU(2)^4 free"] = forced(S, E80)
    out["SU(2)^4 free, without 59"] = forced(S, E80, (59,))
    out["SU(2)^4 free, without 59, 298-301"] = forced(S, E80, (59, 298, 299, 300, 301))
    out["dW/dphi, first terms"] = {k: Terms(S, E80, 4).coupled((k,)) for k in (137, 138, 141, 142)}
    r = {f"{ms:.0e}": [round(v, 3) for v in forces_with(ms)[:2]] for ms in (1e8, 1e9, 1e10, 1e11)}
    lo, hi = 8., 11.
    while hi - lo > .02:
        m = (lo + hi) / 2
        lo, hi = (m, hi) if forces_with(10**m)[0] < .5 else (lo, m)
    out["forces with the forced d masses: miss, 1/alpha"], out["largest m_S (GeV)"] = r, float(f"{10**lo:.2g}")
    for k, v in out.items():
        print(k, v)
    if len(sys.argv) > 1:
        json.dump(out, open(sys.argv[1], "w"), separators=(",", ":"), default=float)
