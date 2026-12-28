# ruff: noqa: E501, E741
r"""Exact bounds from D = 0 alone (task m15-flavour): D = 0 is linear in p = |v|^2 and the logarithm of a product of vevs is concave in p, so the largest value of each product is a convex programme with one answer (no start, no draw).

roof  : largest value of every |v|^2 under D = 0, p <= ROOF^2; least value (is a vev forced?)
pairs : least ln(M_s / m) of every heavy pair = largest product of its entries, one product at a time
Run: python FILE TERMS.pkl OUT.json
"""

import json
import sys

import m15_flavour as mf
import m15_window as mw
import numpy as np
from scipy.optimize import linprog


def largest(d, e, roof, both=()):
    """max of sum e_i ln |v_i| under D = 0: tangents of the logarithm added until the gap is below 1e-6.  Upper value of the outer programme: a bound at every step."""
    k = np.flatnonzero(e)
    cuts = [[x, x / 30, x / 1e3] for x in np.full(len(k), roof**2)]
    n, m = d.n, len(k)
    for _ in range(60):
        rows, rhs = [], []
        for a, i in enumerate(k):
            for x in cuts[a]:                                                  # t <= (ln x + p / x - 1) / 2
                r = np.zeros(n + m)
                r[i], r[n + a] = -0.5 / x, 1
                rows.append(r)
                rhs.append(0.5 * (np.log(x) - 1))
        s = linprog(np.r_[np.zeros(n), -e[k]], A_ub=np.array(rows), b_ub=rhs, A_eq=np.c_[d.q, np.zeros((len(d.q), m))], b_eq=d.d0, bounds=[(0, roof**2)] * n + [(None, None)] * m, method="highs")
        if s.x is None:
            return None, None
        p = s.x[:n]
        true = float(0.5 * e[k] @ np.log(np.maximum(p[k], 1e-30)))
        if -s.fun - true < 1e-6:
            break
        for a, i in enumerate(k):
            cuts[a].append(max(p[i], 1e-12))
    return -s.fun, p


def main(terms, out):
    d, res = mf.Data(terms), {"roof": {}, "pairs": {}}
    for roof in (mf.ROOF, 1.0):
        b = []
        for i in range(d.n):
            r = [linprog(s * np.eye(d.n)[i], A_eq=d.q, b_eq=d.d0, bounds=[(0, roof**2)] * d.n, method="highs") for s in (1, -1)]
            b.append([float(np.sqrt(max(x.x[i], 0))) for x in r])
        s = linprog(np.r_[np.zeros(d.n), 1], A_ub=np.c_[np.eye(d.n), -np.ones(d.n)], b_ub=np.zeros(d.n), A_eq=np.c_[d.q, np.zeros(len(d.q))], b_eq=d.d0, bounds=[(0, None)] * (d.n + 1), method="highs")
        res["roof"][str(roof)] = {"never zero": {v: x for v, x in zip(d.names, b, strict=True) if x[0] > 1e-6}, "largest below the roof": {v: x[1] for v, x in zip(d.names, b, strict=True) if x[1] < roof * 0.999}, "least possible largest vev": float(np.sqrt(s.x[-1]))}
        for t in d.e:
            if t[0] == "mass" and len(d.e[t]):
                v = max((largest(d, e, roof)[0] + c, i) for i, (e, c) in enumerate(zip(d.e[t], d.c[t], strict=True)) if e.sum() <= 9)
                res["pairs"].setdefault(" ".join(map(str, t[1:])) + " " + ",".join(d.fields[t]), {})[str(roof)] = [round(-v[0] - mf.LG, 2), " ".join(d.names[i] for i in np.repeat(np.arange(d.n), d.e[t][v[1]].astype(int)))]
        json.dump(res, open(out, "w"), indent=0)
    for b, (_, r, c) in mw.BLOCKS.items():                                    # a determinant is not above the product of the largest entries of its short side
        for roof in (mf.ROOF, 1.0):
            m = np.array([[res["pairs"].get(f"{b} {i} {j} {x},{y}", {}).get(str(roof), [99])[0] for j, y in enumerate(c)] for i, x in enumerate(r)])
            m = m if m.shape[0] >= m.shape[1] else m.T
            res.setdefault("least sum of ln(M_s / m) by block, one entry at a time", {}).setdefault(str(roof), {})[b] = round(float(np.maximum(m.min(0), 0).sum()), 2)
    json.dump(res, open(out, "w"), indent=0)
    print(json.dumps({k: v for k, v in res.items() if k != "pairs"}, indent=0))
    for k, v in res["pairs"].items():
        if k.startswith(("e75", "W", "L46", "d71")):
            print(k, v)


if __name__ == "__main__":
    main(*sys.argv[1:])
