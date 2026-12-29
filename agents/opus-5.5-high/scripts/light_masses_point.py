# ruff: noqa: E501
"""M1 (551D40AD725A) at its stored 35-vev zero (R8173), supersymmetry broken: size of every entry from the vevs of the point (task light-masses).

Same rules as light_masses_orders.py, with the largest product of the actual |vevs| (at most MOST of them, integer programme) in place of a number of vevs; written as -ln(size), so light_masses_scales.case runs with v = 1/e.
W entries: positive powers, charges and classes only (the complete string rule is not asked: an upper estimate).  Eaten directions: random in their class.
Control: masses of the extra pairs and Yukawas in W against the stored ones of m1-exact (p3_1_0.1).
Also: a whole R class of any string with equal vevs, V = CLASSES.pkl@CLASS@V and tables = -.
Run: python FILE LABELS.pkl m1_exact_vacuum.json m1_exact_tables.json OUT.json [most vevs] [seeds]
"""

import itertools
import json
import pickle
import sys
import time

import light_masses_scales as ls
import numpy as np
from generic_count_lib import Model, reduce
from generic_count_sets import Count
from light_masses_orders import OPS, Signed
from scipy.optimize import LinearConstraint, milp


class Sizes(Signed):
    def __init__(self, m, on, logs, most):
        super().__init__(m, on, most)
        n = len(on)
        self.count = self.cost.copy()
        self.cost = np.r_[-logs, -logs, np.zeros(len(self.cost) - 2 * n)]
        self.pos = self.bd.ub.copy()
        self.pos[n : 2 * n] = 0
        self.n = n

    def size(self, v, sign):
        """-ln of the largest product of vevs with these charges; conjugated ones allowed if SIGN."""
        v = tuple(int(q) for q in v)
        if (v, sign) not in self.memo:
            if not any(q % md if md else q for q, md in zip(v, self.m.mod, strict=True)):
                self.memo[v, sign] = 0.0
            else:
                bd = type(self.bd)(self.bd.lb, self.bd.ub if sign else self.pos)
                z = milp(self.cost, constraints=[LinearConstraint(self.a, v, v), LinearConstraint(self.count[None], 1, self.most)], bounds=bd, integrality=np.ones(len(self.cost)), options={"time_limit": 10})
                self.memo[v, sign] = None if z.x is None else float(z.fun)
        return self.memo[v, sign]


def main(labels, vac, tables, out, most="12", seeds="11"):
    t0 = time.time()
    ct = Count(Model(labels))
    m = ct.m
    if vac.count("@") == 2:                                        # CLASSES.pkl@CLASS@V: every field of the class on, all vevs equal to V
        name, i, v = vac.split("@")
        with open(name, "rb") as h:
            nm = pickle.load(h)[int(i)]["names"]
        w = {"names": nm, "vevs": [[float(np.log(float(v))), 0]] * len(nm)}
    else:
        w = json.load(open(vac))
    c = m.c
    at = {c.name[j]: j for j in range(len(c.name)) if c.name[j]}
    on = [at[n] for n in w["names"]]
    logs = np.array([v[0] for v in w["vevs"]])
    b, s = m.lattice(on), Sizes(m, on, logs, int(most))
    ks = {reduce(b, (1 - k) * m.t): k for k in range(3)}
    f = {ty: [j for j, z in enumerate(m.type) if z == ty] for ty in ("Q", "u", "d", "L", "H", "e", "Qb", "db", "eb")}
    print("fields", {t: len(v) for t, v in f.items()}, "eaten", {t: len(v) for t, v in ct.gold.items()}, flush=True)
    eaten = {t: [[c.name[j] for j in f[t] if reduce(b, m.x[j]) == reduce(b, g)] for g in v] for t, v in ct.gold.items() if t in f}
    res = {}
    for op, ty in OPS.items():
        if op == "LLHH":
            continue
        ty, o, cnt = ty.split(), {}, {}
        for fs in itertools.product(*(f[x] for x in ty)):
            if any(ty[i] == ty[i + 1] and fs[i] > fs[i + 1] for i in range(len(ty) - 1)) or (op in ("LLe", "udd") and len(set(fs)) < 3) or (op == "QQQL" and len(set(fs[:3])) == 1):
                continue
            x = m.x[list(fs)].sum(0)
            k = ks.get(reduce(b, x))
            nm = " ".join(c.name[j] for j in fs)
            v = (1 - (k or 0)) * m.t - x
            o[nm] = [-1, None, None] if k is None else [k, s.size(v, False) if k == 0 else None, s.size(v, True)]
            cnt.setdefault(o[nm][0], []).append(o[nm][1] if k == 0 else o[nm][2])
        res[op] = o
        print(op, {k: (len(v), sum(z is None for z in v), "largest", np.exp(-min((z for z in v if z is not None), default=99)).round(5)) for k, v in sorted(cnt.items())}, f"{time.time() - t0:.0f} s", flush=True)
    d = {"names": w["names"], "eaten": eaten, "orders": res, "scales": {}}
    if tables != "-":
        p = json.load(open(tables))["physics"]["p3_1_0.1"]["draws"][0]
        d["stored"] = {k: p[k] for k in ("masses, GeV", "up", "down", "leptons")}
        print("stored", d["stored"])
    for ms in (3e3, 1e5, 1e7, 1e9, 1e10, 1e11, 5e11, 1e12, 1e13):
        z = ls.median([ls.case(res, float(np.exp(-1)), ms, i, None, eaten) for i in range(int(seeds))])
        d["scales"][f"{ms:.0e}"] = z
        e = lambda q: "[" + " ".join(f"{i:.0e}" for i in q) + "]" if isinstance(q, list) else f"{q:.1e}"  # noqa: E731
        print(f"{ms:.0e}", {k: ({a: e(b) for a, b in q.items()} if isinstance(q, dict) else e(q)) for k, q in z.items()}, flush=True)
    with open(out, "w") as h:
        json.dump(d, h)


if __name__ == "__main__":
    main(*sys.argv[1:])
