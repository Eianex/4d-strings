# ruff: noqa: E501
"""M14 with the R symmetries of classes 61 and 69 of R8261, every allowed neutral field on: U(1) left, D = 0, and the least number of vevs of every mass, Yukawa and proton operator (task m14-vacuum, step 1).

Entries whose classes do not add up to the class of W are absent at every order; so are those without non-negative powers (linear programme, charges and H-momentum).  The others get the least
number of vevs from an integer programme, each solution then put through the complete rule (whole left and right momentum, images under the exchange): 'least' passes it.
No F equation is looked at: a ceiling, not a vacuum.
Run: python FILE LABELS.pkl CLASSES.pkl CLASS OUT.json [most vevs] [SETS.jsonl LINE: take the fields on from there]
"""

import itertools
import json
import pickle
import sys
import time

import numpy as np
import top_recheck_m14_late as late
import top_recheck_second as se
import top_recheck_vacua as tv
from generic_count_lib import Model, reduce
from generic_count_sets import Count
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

TYPES = ("Q", "u", "d", "L", "H", "e", "Qb", "db", "eb")
# one choice of components with zero colour, isospin and hypercharge per operator
OPS = {
    "mass Q": [("Q", (0, 1, 1, 1)), ("Qb", (0, -1, -1, -1))],
    "mass d": [("d", (1, 0, 0, 2)), ("db", (-1, 0, 0, -2))],
    "mass e": [("e", (0, 0, 0, 6)), ("eb", (0, 0, 0, -6))],
    "mass L": [("H", (0, 0, 1, 3)), ("L", (0, 0, -1, -3))],
    "QuH": [("Q", (0, 1, 1, 1)), ("u", (0, -1, 0, -4)), ("H", (0, 0, -1, 3))],
    "QdL": [("Q", (0, 1, 1, 1)), ("d", (0, -1, 0, 2)), ("L", (0, 0, -1, -3))],
    "LLe": [("L", (0, 0, 1, -3)), ("L", (0, 0, -1, -3)), ("e", (0, 0, 0, 6))],
    "udd": [("u", (1, 0, 0, -4)), ("d", (-1, 1, 0, 2)), ("d", (0, -1, 0, 2))],
    "QQQL": [("Q", (0, 1, 1, 1)), ("Q", (1, -1, 1, 1)), ("Q", (-1, 0, -1, 1)), ("L", (0, 0, -1, -3))],
    "uude": [("u", (1, 0, 0, -4)), ("u", (-1, 1, 0, -4)), ("d", (0, -1, 0, 2)), ("e", (0, 0, 0, 6))],
}


class Orders:
    def __init__(self, labels, names):
        self.ct = ct = Count(Model(labels))
        self.m, c = ct.m, ct.m.c
        self.idx = {c.name[j]: j for j in range(len(c.name)) if c.name[j]}
        self.on = [self.idx[n] for n in names]
        self.b = self.m.lattice(self.on)
        self.t = reduce(self.b, self.m.t)
        tv.KEY["ALL"], keep = ct.m.d["key"], tv.support
        tv.support = lambda name: names
        self.s = s = tv.Set("ALL")
        tv.support = keep
        self.lab = [tuple(s.c.c.sign * v for v in x) for x in s.c.c.lab.tolist()]
        self.st, self.k = s.c.st, len(names)
        # fields by type: Content index and one state for every weight, through the common difference of charges of a root
        self.field = {ty: [j for j in range(len(c.type)) if c.type[j] == ty] for ty in TYPES}
        self.base = {}
        at = {}
        for i, n in s.name.items():
            at.setdefault(n, []).append(i)
        for ty in TYPES:
            for j in self.field[ty]:
                assert len(at[c.name[j]]) == 1
                self.base[j] = at[c.name[j]][0]
            assert len({self.lab[self.base[j]] for j in self.field[ty]}) == 1
        self.comp, self.memo = {}, {}

    def component(self, ty, w):
        """{field: state} at the weight w: one difference of charges for all the fields of the type."""
        if (ty, w) not in self.comp:
            if w == self.lab[self.base[self.field[ty][0]]]:
                self.comp[ty, w] = {j: self.base[j] for j in self.field[ty]}
            else:
                pool, by = [i for i, x in enumerate(self.lab) if x == w], {}
                for j in self.field[ty]:
                    for i in pool:
                        if self.st[i]["r"] == self.st[self.base[j]]["r"]:
                            by.setdefault(tuple((self.s.c.q[i] - self.s.c.q[self.base[j]]).tolist()), {})[j] = i
                best = max(by.values(), key=len)
                assert len(best) == len(self.field[ty])
                self.comp[ty, w] = best
        return self.comp[ty, w]

    def least(self, ids, most, tries=6, seed=0):
        """(least vevs by charges, sectors, H; least vevs that pass the complete rule; one term), None = none up to MOST, 'time' if the solver stopped."""
        s, c, on, D = self.s, self.s.c, self.s.on, se.D
        k, nb = self.k, len(ids)
        if c.term(ids):
            return 0, 0, ""
        q, g, r = c.q[on].astype(float), c.g[on].astype(float), c.r[on][:, 1:].astype(float)
        A = [np.r_[row, np.zeros(6)] for row in q.T]
        b = list(-c.q[ids].sum(0).astype(float))
        for t, mod in enumerate((2, 3, 3)):
            e = np.zeros(6)
            e[t] = -mod
            A.append(np.r_[g[:, t], e])
            b.append(-float(c.g[ids].sum(0)[t]))
        for t in range(3):                                         # m_t D = (N - 2) D / 2 - sum r, N = vevs + nb
            e = np.zeros(6)
            e[3 + t] = D
            A.append(np.r_[r[:, t] - D / 2, e])
            b.append((nb - 2) * D / 2 - float(c.r[ids].sum(0)[1 + t]))
        A, b = np.array(A), np.array(b)
        bd = Bounds(np.r_[np.zeros(k), np.full(3, -99.0), np.zeros(3)], np.r_[np.full(k, 9.0), np.full(6, 99.0)])
        rng, first, low = np.random.default_rng(seed), None, 1
        one = np.r_[np.ones(k), np.zeros(6)]
        if linprog(one, A_eq=A, b_eq=b, bounds=np.c_[bd.lb, bd.ub], method="highs").status == 2:
            return None, None, "never by charges" if linprog(one, A_eq=A, b_eq=b, bounds=np.c_[bd.lb, np.full(k + 6, np.inf)], method="highs").status == 2 else "none"
        while low <= most:
            z = milp(one, constraints=[LinearConstraint(A, b, b), LinearConstraint(one[None], low, most)], bounds=bd, integrality=np.ones(k + 6), options={"time_limit": 20})
            if z.x is None:
                return first, None, "none" if z.status == 2 else "time"
            n = round(z.fun)
            first = first or n
            for t in range(tries):
                if t:
                    z = milp(np.r_[rng.random(k), np.zeros(6)], constraints=[LinearConstraint(A, b, b), LinearConstraint(one[None], n, n)], bounds=bd, integrality=np.ones(k + 6), options={"time_limit": 20})
                    if z.x is None:
                        continue
                x = np.rint(z.x[:k]).astype(int)
                full = [*ids, *(on[a] for a in range(k) for _ in range(x[a]))]
                assert c.term(full, True), "programme and rules disagree"
                if c.term(full):
                    return first, n, " ".join(s.name[on[a]] + (f"^{x[a]}" if x[a] > 1 else "") for a in range(k) if x[a])
            low = n + 1
        return first, None, "none"

    def table(self, op, most):
        """{(fields): (by charges, complete, term)} of the entries allowed by the classes; the rest is absent at every order."""
        parts, m, out = OPS[op], self.m, {}
        co = [self.component(*p) for p in parts]
        for fs in itertools.product(*(self.field[ty] for ty, _ in parts)):
            same = [f for (ty, _), f in zip(parts, fs, strict=True) if ty == ("Q" if op == "QQQL" else "u" if op == "uude" else "d" if op == "udd" else "L" if op == "LLe" else None)]
            if len(same) > 1 and (list(same) != sorted(same) or (len(set(same)) == 1)):
                continue                                           # equal fields once; one flavour alone vanishes by the epsilons
            if reduce(self.b, m.x[list(fs)].sum(0)) != self.t:
                continue
            key = tuple(sorted(co[a][f] for a, f in enumerate(fs)))
            if key not in self.memo:
                self.memo[key] = self.least(list(key), most)
            out[fs] = self.memo[key]
        return out


def main(labels, classes, which, out, most="14", sets=None, line=None):
    t0 = time.time()
    if sets:
        names = json.loads(open(sets).read().splitlines()[int(line)])["on"]
    else:
        with open(classes, "rb") as h:
            names = pickle.load(h)[int(which)]["names"]
    o = Orders(labels, names)
    ct, c = o.ct, o.m.c
    pos = [ct.neu.tolist().index(j) for j in o.on]
    cnt = ct.count(pos, o.b, positive=True)
    f = ct.cone(pos)
    res = {"class": which, "fields on": len(names), "names": names, "extra U(1) left (acting on matter, all)": ct.leftover(pos), "hidden generators left": cnt["unbroken"], "fields that D = 0 keeps on": len(f) if f else 0,
           "F equations fed at some order": cnt["F"], "relations": cnt["relations"], "D-flat directions": cnt["D-flat"], "operators": {}}
    print({k: v for k, v in res.items() if k not in ("names", "operators")}, flush=True)
    for op in OPS:
        t = o.table(op, int(most))
        res["operators"][op] = {" ".join(c.name[j] for j in fs): v for fs, v in t.items()}
        got = sorted(v[1] for v in t.values() if v[1] is not None)
        print(op, "allowed by classes", len(t), "least vevs", {n: got.count(n) for n in sorted(set(got))}, "without one", len(t) - len(got), {v[2] for v in t.values() if v[1] is None}, f"{time.time() - t0:.0f} s", flush=True)
        with open(out, "w") as h:
            h.write(json.dumps(res, default=lambda x: x.item()) + "\n")


if __name__ == "__main__":
    assert late
    main(*sys.argv[1:])
