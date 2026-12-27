# ruff: noqa: E501
r"""Masses and forces at a zero of F and D found by m13_zero.py on a set of relations3_sets.py (task relations-3).

Mass of a pair from W: the largest product of the vevs of THIS point that the charges allow (all degrees to 40 vevs, m13_point.largest: coefficient 1 times 2.5^(degree - 3)), pairs matched for the largest product: orders of magnitude.
Pairs with mass from K and the superpartners at m_S.  Forces at one loop, no string thresholds.
Run: python FILE LABELS.pkl ZERO.json OUT.json 'PATTERN'
"""

import json
import sys

import a2cubed_rank_tests as rt
import numpy as np
from generic_count_lib import Model, inside
from generic_count_sets import Count
from m13_point import largest
from relations3_order9 import D, E, L, Q, U
from scipy.optimize import linear_sum_assignment

TY = {"Q": Q, "u": U, "d": D, "e": E, "L": L, "W": (0, 0, 2, 0), "8": (1, 1, 0, 0)}
KIND = (("Q", "Qb", "Q"), ("u", "ub", "u"), ("d", "db", "d"), ("e", "eb", "e"), ("L", "H", "L"), ("W", "T0,0,2,0", "T0,0,2,0"), ("8", "T1,1,0,0", "T1,1,0,0"))


def masses(m, on, logs, light, mu_light=True):
    """{kind: [(mass, degree)]} of the pairs with mass from W; the pairs LIGHT and the Higgs pair are the lightest ones and are taken off."""
    b, st, out = m.lattice(on), {}, {}
    for j, t in enumerate(m.type):
        st.setdefault(t, []).append(j)
    for name, a, x in KIND:
        if a not in st or x not in st:
            continue
        memo = {}

        def get(i, k, memo=memo, a=a, x=x):
            if (a == x and i != k) or not inside(b, m.t - m.x[i] - m.x[k]):
                return None
            key = tuple(sorted([(*m.x[i].tolist(), *m.c.r[i].tolist()), (*m.x[k].tolist(), *m.c.r[k].tolist())]))
            if key not in memo:
                memo[key] = largest(m, on, logs, [i, k])
            return memo[key]
        g = [[get(i, k) for k in st[x]] for i in st[a]]
        cost = np.array([[-(z or (-1e3, 0))[0] for z in r] for r in g])
        u, v = linear_sum_assignment(cost)
        got = sorted(((float(np.exp(-cost[p, q])), g[p][q][1]) if g[p][q] else (0.0, 0) for p, q in zip(u, v, strict=True)), reverse=True)
        eaten = sum(tuple(t) == TY[name] for t in m.c.d["eat type"])          # pairs eaten by broken vectors with Standard Model charge
        n = len(got) - light.get(name, 0) - (name == "L") - eaten
        out[name] = got[:n]
    return out


def forces(ms, light, m_s):
    """(least largest error of 1/alpha at the three forces, common 1/alpha at the string scale) with every mass given; light pairs and superpartners at M_S (GeV)."""
    b = {k: np.array(rt.db(t), float).reshape(-1) / 2 / np.pi for k, t in TY.items()}
    best = (99.0,)
    for x in np.arange(1, 26, 0.05):
        big = 5.27e17 * np.sqrt(4 * np.pi / x)
        r = rt.INV - rt.SM * np.log(big / rt.MZ) / 2 / np.pi - rt.SUSY / 2 / np.pi * np.log(big / m_s) - x * rt.K
        r = r - sum((b[k] * -np.log(min(w, 1)) for k, v in ms.items() for w, _ in v), np.zeros(3)) - sum((n * b[k] * np.log(big / m_s) for k, n in light.items()), np.zeros(3))
        best = min(best, (round(float(np.abs(r).max()), 3), round(float(x), 2), [round(float(v), 2) for v in r]))
    return best


def main(labels, zero, out, pattern):
    light = json.loads(pattern)
    m, res = Count(Model(labels)).m, []
    z0 = json.load(open(zero))
    on = [m.c.name.index(z) for z in z0["on"]]
    for d in z0["draws"]:
        for z in [d, *d.get("then", [])][-1:]:
            if "vevs" not in z:
                continue
            ms = masses(m, on, np.array(z["vevs"])[:, 0], light)
            f = {f"{v:.0e}": forces(ms, light, v) for v in (1e3, 3e3, 1e4, 1e6, 1e9)}
            res.append({"V": z["V"], "largest vev": z["largest"], "masses in string units, degree": {k: [(float(f"{w:.2g}"), n) for w, n in v] for k, v in ms.items()}, "forces": f})
            print(json.dumps(res[-1]), flush=True)
    json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    main(*sys.argv[1:])
