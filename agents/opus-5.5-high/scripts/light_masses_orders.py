# ruff: noqa: E501
"""M14, R class 61, supersymmetry broken: how many powers of m_S and how many vevs every mass, Yukawa and proton operator needs (task light-masses).

w = class of W (3 w = 0).  An operator of chiral fields of class s = w (1 - k) appears with k powers of m_S / M:  k = 0 in W;  k = 1 from K (class 0: X^+ O / M^2, or the gravitino mass);
k = 2 at second order (class 2 w).  Vevs may enter conjugated when k > 0; an entry with k = 0 that W cannot give with positive powers appears at second order, m_S m_S^* / M^2, also with conjugated vevs.
Number of vevs with either sign: integer programme on the whole charges (Model.x of generic_count_lib: 22 gauge charges, sectors, right-moving numbers), a LOWER bound (no invariance under broken hidden groups checked).
Run: python FILE LABELS.pkl m14_vacuum_orders.json OUT.json [most vevs]
"""

import itertools
import json
import sys
import time

import numpy as np
from generic_count_lib import Model, reduce
from scipy.optimize import Bounds, LinearConstraint, milp

OPS = {"mass Q": "Q Qb", "mass d": "d db", "mass e": "e eb", "mass L": "H L", "QuH": "Q u H", "QdL": "Q d L", "LLe": "L L e", "udd": "u d d", "QQQL": "Q Q Q L", "uude": "u u d e", "LLHH": "L L H H"}
SETS = {"all 46 fields on": "class 61, every field on", "25 vevs": "class 61, 11 pairs", "22 vevs": "class 61, families, H_u 68.1"}


class Signed:
    def __init__(self, m, on, most):
        self.m, self.most, self.memo = m, most, {}
        x = m.x[on].astype(float)
        mod = [i for i, q in enumerate(m.mod) if q]
        n, z = len(on), len(mod)
        wrap = np.zeros((len(m.mod), z))
        for a, i in enumerate(mod):
            wrap[i, a] = m.mod[i]
        self.a = np.c_[x.T, -x.T, wrap]
        self.cost = np.r_[np.ones(2 * n), np.zeros(z)]
        self.bd = Bounds(np.r_[np.zeros(2 * n), np.full(z, -9999.0)], np.r_[np.full(2 * n, float(most)), np.full(z, 9999.0)])

    def least(self, v):
        """Least number of vevs, conjugated or not, whose charges add to V; None above MOST."""
        v = tuple(int(q) for q in v)
        if v not in self.memo:
            if not any(q % md if md else q for q, md in zip(v, self.m.mod, strict=True)):
                self.memo[v] = 0
            else:
                z = milp(self.cost, constraints=[LinearConstraint(self.a, v, v), LinearConstraint(self.cost[None], 1, self.most)], bounds=self.bd, integrality=np.ones(len(self.cost)), options={"time_limit": 20})
                self.memo[v] = None if z.x is None else round(z.fun)
        return self.memo[v]


def main(labels, orders, out, most="12"):
    m, t0 = Model(labels), time.time()
    c, w = m.c, json.load(open(orders))
    at = {c.name[j]: j for j in range(len(c.name)) if c.name[j]}
    f = {ty: [j for j, z in enumerate(m.type) if z == ty] for ty in ("Q", "u", "d", "L", "H", "e", "Qb", "db", "eb")}
    res = {}
    for tag, key in SETS.items():
        on = [at[n] for n in w[key]["names"]]
        b, s = m.lattice(on), Signed(m, on, int(most))
        ks = {reduce(b, (1 - k) * m.t): k for k in range(3)}
        assert len(ks) == 3
        res[tag] = {}
        for op, ty in OPS.items():
            ty = ty.split()
            o = {}
            for fs in itertools.product(*(f[x] for x in ty)):
                if any(ty[i] == ty[i + 1] and fs[i] > fs[i + 1] for i in range(len(ty) - 1)):
                    continue
                if (op in ("LLe", "udd") and len(set(fs)) < 3) or (op == "QQQL" and len(set(fs[:3])) == 1):
                    continue
                x = m.x[list(fs)].sum(0)
                k = ks.get(reduce(b, x))
                nm = " ".join(c.name[j] for j in fs)
                if k is None:                                      # forbidden by more than the R class
                    o[nm] = [-1, None, None]
                    continue
                hol = w[key]["operators"].get(op, {}).get(nm, [None, None])[1] if k == 0 else None
                o[nm] = [k, hol, s.least((1 - k) * m.t - x)]       # power of m_S / M, vevs in W, vevs with either sign
            res[tag][op] = o
            cnt = {}
            for k, h, n in o.values():
                cnt.setdefault((k, "W" if h is not None else "K"), []).append(h if h is not None else 99 if n is None else n)
            print(tag, op, {q: (len(v), min(v), sorted(v)[len(v) // 2]) for q, v in sorted(cnt.items())}, f"{time.time() - t0:.0f} s", flush=True)
    with open(out, "w") as h:
        json.dump(res, h)


if __name__ == "__main__":
    main(*sys.argv[1:])
