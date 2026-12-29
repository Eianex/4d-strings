# ruff: noqa: E501, E741
"""Can the light Higgs of M33 contain the top doublets, for every parity that breaks all U(1)s and allows Majorana masses?  (task m33-base)

For each parity of m33_parities.py: is there a set of even neutral fields with D = 0, with every equation F = 0 of the cubic W without a lonely term, and without the products that give both top doublets a mass (TOP)?  One integer programme each; no multiplet rule, any size of the values up to X = 1000.
Run: python m33_top.py PARITIES.json OUT.json
"""
import json
import sys
from collections import Counter

import numpy as np
from m33_orders import Setting, Terms
from m33_parities import TOP
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import coo_matrix


def feasible(S, E, W3, fterms, never, xmax=1000.):
    s, n = S.s, len(E)
    at = {f: i for i, f in enumerate(E)}
    A = s.P.sum(0)
    w = np.linalg.svd(np.vstack([s.P[E], A]), full_matrices=False)
    B = w[2][w[1] > 1e-6]
    q, b = s.P[E] @ B.T, -B @ A / 12
    rows, lo, hi, nv, y = [], [], [], 2 * n, {}

    def add(d, a, c):
        rows.append(d)
        lo.append(a)
        hi.append(c)
    for j in range(len(b)):
        add({n + i: q[i, j] for i in range(n)}, b[j], b[j])
    for i in range(n):
        add({n + i: 1, i: -xmax}, -np.inf, 0)
        add({n + i: 1, i: -.01}, 0, np.inf)
    for m in never:
        if set(m) <= set(E):
            add({at[f]: 1 for f in set(m)}, -np.inf, len(set(m)) - 1)
    if fterms:
        F = {}
        for m in W3:
            for k in m:
                r = list(m)
                r.remove(k)
                if set(r) <= set(E):
                    F.setdefault(k, set()).add(tuple(r))
        for ms in F.values():
            for m in ms:
                if m not in y:
                    y[m] = nv
                    nv += 1
                    for f in m:
                        add({y[m]: 1, at[f]: -1}, -np.inf, 0)
                    add({y[m]: -1, **{at[f]: 1 for f in m}}, -np.inf, len(m) - 1)
            for m in ms:                                               # no lonely term
                d = {y[x]: 1 for x in ms if x != m}
                d[y[m]] = -1
                add(d, 0, np.inf)
    r = [(a, k, v) for a, d in enumerate(rows) for k, v in d.items()]
    M = coo_matrix(([t[2] for t in r], ([t[0] for t in r], [t[1] for t in r])), shape=(len(rows), nv)).tocsr()
    ub = np.ones(nv)
    ub[n:2 * n] = xmax
    integ = np.ones(nv)
    integ[n:2 * n] = 0
    z = milp(np.r_[np.zeros(n), np.ones(n), np.zeros(nv - 2 * n)], constraints=LinearConstraint(M, lo, hi), integrality=integ, bounds=Bounds(np.zeros(nv), ub), options={"time_limit": 60, "mip_rel_gap": 1.})
    return z.status, None if z.x is None else {E[i]: round(float(z.x[n + i]), 2) for i in range(n) if z.x[i] > .5}


if __name__ == "__main__":
    S = Setting("M33")
    N = S.fields("N")
    W3 = Terms(S, N, 3).coupled((), lo=3)[3]
    D = json.load(open(sys.argv[1]))["rows"]
    K = np.vstack(list(S.conf.values()))
    out, c = [], Counter()
    for r in D:
        a = r.get("any")
        if not a or a["U(1) left"] or a["Majorana"] < 2:
            continue
        o = np.zeros(S.n, bool)
        o[S.perm] = (S.Xp @ np.array(r["z"]) % 2).astype(bool)
        E = [i for i in N if not o[i] and (not r["SU(2)^4 whole"] or np.abs(K @ S.s.P[i]).max() < 1e-6)]
        never = [m for j, m in TOP if not o[j]]
        v = {k: feasible(S, E, W3, f, t) for k, f, t in (("D, F3", 1, ()), ("D, F3, top", 1, never))}
        e = {"z": r["z"], "SU(2)^4 whole": r["SU(2)^4 whole"], "pairs without mass": a.get("pairs without mass"), **{k: x[1] for k, x in v.items()}, "status": [x[0] for x in v.values()]}
        out.append(e)
        c[r["SU(2)^4 whole"], sum(a.get("pairs without mass", {}).values()), tuple((k, x[1] is not None, x[0]) for k, x in v.items())] += 1
        json.dump(out, open(sys.argv[2], "w"))
    for k, v in c.items():
        print(v, k)
