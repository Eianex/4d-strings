# ruff: noqa: E501
r"""The zero of F and D of M13 that keeps a matter parity, looked at as a point: unbroken U(1), mass of every extra pair, forces (task m13, step 4).

Mass of a pair from W: the largest product of the vevs of THIS point that the charges allow in W with the two fields (integer programme over all degrees, at most 40 vevs), times 2.5^(degree - 3) (growth of the
coefficients, g_st Lambda) and one coefficient of size 1.  Pairs are matched so that the product of masses is largest.  An order of magnitude: the coefficients above degree 3 are not known.
Forces: one loop, no thresholds, those masses, the pair without mass in W at the scale of the superpartners.
Run: python FILE LABELS.pkl SETS.jsonl LINE ZERO.json OUT.json
"""

import json
import sys

import controlled_sets_point as cp
import numpy as np
import sympy as sy
from generic_count_lib import Model, inside
from generic_count_sets import Count
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, milp

GROW = np.log(2.5)


def largest(m, on, logs, f, most=40):
    """(log of the largest product, degree) among the products of ON that fill W with the fields F, or None."""
    c, mod = m.c, np.array(m.mod)
    k, n = np.flatnonzero(mod > 0), len(on)
    a = np.zeros((len(mod) + 3, n + len(k)))
    a[: len(mod), :n] = np.array(m.x[on]).T
    a[k, n + np.arange(len(k))] = mod[k]
    a[len(mod) :, :n] = c.r[on].T
    r, top = (m.t - m.x[list(f)].sum(0)).astype(float), -6 - c.r[list(f)].sum(0)
    s = milp(np.r_[-(logs + GROW), np.zeros(len(k))], constraints=LinearConstraint(a, np.r_[r, np.full(3, -np.inf)], np.r_[r, top]), integrality=np.ones(n + len(k)),
             bounds=Bounds(np.r_[np.zeros(n), np.full(len(k), -1e4)], np.r_[np.full(n, most), np.full(len(k), 1e4)]), options={"time_limit": 20})
    return None if s.x is None else (-s.fun - GROW, int(round(s.x[:n].sum())) + 2)


def main(labels, sets, line, zero, out):
    rec = [json.loads(z) for z in open(sets)][int(line)]
    ct = Count(Model(labels))
    m = ct.m
    c = m.c
    at = {c.name[j]: j for j in ct.neu}
    on = [at[z] for z in rec["on"]]
    b = m.lattice(on)
    st = {}
    for j, t in enumerate(m.type):
        st.setdefault(t, []).append(j)
    res = {"key": rec["key"], "on": rec["on"], "points": []}
    null = [np.array(sy.Matrix(v * sy.ilcm(*[x.q for x in v])).tolist(), dtype=object).ravel() for v in sy.Matrix(m.gauge[on].astype(int).tolist()).nullspace()]
    q = np.array([[int(sum(int(x) * y for x, y in zip(g, v, strict=True))) for v in null] for g in m.gauge])
    ch = [j for j, t in enumerate(m.type) if t != "1"]
    q = q[:, list(sy.Matrix(q[ch].tolist()).rref()[1])]
    res["charges under the unbroken U(1) of the matter"] = {t: sorted({(*map(int, q[j]), sum(np.array_equal(q[j], q[i]) for i in st[t])) for j in (st[t] if t != "1" else ct.neu)}) for t in st}
    print(res["charges under the unbroken U(1) of the matter"])
    for d in json.load(open(zero))["draws"]:
        z = ([y for y in [d, *d.get("then", [])] if "vevs" in y] or [None])[-1]
        if z is None:
            continue
        logs, row, mass = np.array(z["vevs"])[:, 0], {}, {}
        for name, a, x in (("Q", "Qb", "Q"), ("d", "db", "d"), ("e", "eb", "e"), ("L", "H", "L"), ("W", "T0,0,2,0", "T0,0,2,0")):
            g = {(i, k): largest(m, on, logs, [i, k]) for i in st[a] for k in st[x] if (a != x or i == k) and inside(b, m.t - m.x[i] - m.x[k])}
            cost = np.array([[-(g.get((i, k)) or (-1e3, 0))[0] for k in st[x]] for i in st[a]])
            i, k = linear_sum_assignment(cost)
            got = sorted(((float(f"{np.exp(-cost[u, v]):.2g}"), g[st[a][u], st[x][v]][1]) for u, v in zip(i, k, strict=True) if cost[u, v] < 900), reverse=True)
            row[name] = [*got, *([[0.0, 0]] * (len(st[a]) - len(got)))]
            mass[name] = [w * cp.GEV for w, _ in row[name]]
        mass["L"] = mass["L"][:-1]                                 # the last doublet pair is the Higgs pair
        o = {"V": z["V"], "largest vev": z["largest"], "median vev": float(np.median(np.exp(logs))), "mass in string units, degree": row, "forces": {f"superpartners at {s:.0e}": cp.forces(mass, s)["miss"] for s in (3e3, 1e4)}}
        res["points"].append(o)
        print(o, flush=True)
    json.dump(res, open(out, "w"), indent=0, default=float)


if __name__ == "__main__":
    main(*sys.argv[1:])
