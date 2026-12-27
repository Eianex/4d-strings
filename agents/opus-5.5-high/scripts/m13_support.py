# ruff: noqa: E501
r"""Sets of the 32 neutral fields that the proton Z3 leaves invariant in M13: D = 0 with F absent (or two cubics balanced) and as many massive pairs as possible (task m13, step 3).

W has five cubics, nothing at degrees 4 to 9 and 16, 15, 124 products at 10, 11, 12 (m13_terms.py).  Mixed integer programme: y_i field on, p_i = |x_i|^2.
F      every derivative of every product of W up to TOP has a factor off; for F_58 and F_93 the two cubics may be on together ("balanced"), if the bound LOW is 3;
       products of higher degree are added when a solution switches them on (integer programme over all degrees, controlled_sets_point.first);
D      sum p q = - trace / 48 pi^2 for the Cartan charges, 0.001 T^2 y <= p <= T^2 y;
masses a matching of the pairs, each entry fed by a product of W with at most K vevs; the light doublet pair is left out.
Run: python FILE LABELS.pkl TERMS.pkl MASSES.pkl OUT.jsonl K TOP LOW T SECONDS NEED      NEED: least number of massive pairs (0: the most)
"""

import json
import pickle
import sys
import time
from collections import Counter

import controlled_sets_point as cp
import numpy as np
import scipy.sparse as sp
from generic_count_lib import Model
from generic_count_sets import Count
from scipy.optimize import Bounds, LinearConstraint, milp

FI = 1 / (48 * np.pi**2)


def model(labels):
    ct = Count(Model(labels, 0))
    ct.neu = np.array([j for j in ct.neu if ct.m.c.phase[j] == 0])
    ct.dq = ct.m.c.q[ct.neu].astype(float) / float(ct.m.c.d["U"])
    return ct


class Programme:
    def __init__(self, ct, terms, masses, most, top, low, t):
        self.ct, self.t, self.most, self.n = ct, t, most, len(ct.neu)
        self.f = {}                                                # field -> {support of a derivative: degree}
        for k, ms in terms.items():
            if k <= top:
                for r in ms:
                    for j in set(r):
                        q = list(r)
                        q.remove(j)
                        self.f.setdefault(j, {})[tuple(sorted(set(q)))] = k
        self.low, self.masses = low, masses
        self.no = []                                               # supports forbidden for other reasons

    def solve(self, seconds=60, need=None, force=(), off=(), want=None, weight=0.02, cap=None):
        n, var, rows, prod = self.n, 2 * self.n, [], {}

        def pv(s):
            nonlocal var
            if len(s) == 1:
                return s[0]
            if s not in prod:
                prod[s] = var
                var += 1
            return prod[s]

        for _, v in self.f.items():
            cub = [s for s, k in v.items() if k <= self.low]
            for s, k in v.items():
                other = [q for q in cub if q != s] if k <= self.low else []
                co = Counter({i: 1 for i in s})
                for q in other:
                    co[pv(q)] -= 1
                rows.append((list(co.items()), -np.inf, len(s) - 1))
        for s in self.no:
            rows.append(([(i, 1) for i in s], -np.inf, len(s) - 1))
        edges = []
        for k, (a, b, _, e) in self.masses.items():
            for (i, j), v in e.items():
                by = {}
                for m, _, r in v:
                    s = tuple(sorted(set(r)))
                    if m <= self.most:
                        by.setdefault(m, set()).add(s)
                for m, ss in by.items():
                    edges.append([k, i, j, m, ss, var])
                    var += 1
        for k, i, j, m, ss, v in edges:
            if () not in ss:
                rows.append(([(v, 1), *((pv(s), -1) for s in ss)], -np.inf, 0))
        for s, v in prod.items():
            for i in s:
                rows.append(([(v, 1), (i, -1)], -np.inf, 0))
        for i in range(n):
            rows.append(([(n + i, 1), (i, -1)], -np.inf, 0))
            rows.append(([(i, 3e-3), (n + i, -1)], -np.inf, 0))
        for q, d in zip(self.ct.dq.T, self.ct.dt * FI, strict=True):
            if np.abs(q).max() > 1e-12:
                rows.append(([(n + i, q[i] * self.t**2) for i in np.flatnonzero(np.abs(q) > 1e-12)], d, d))
        cost = np.zeros(4 * var)
        for k, (a, b, _, _) in self.masses.items():
            es = [e for e in edges if e[0] == k]
            for ax, z in ((1, a), (2, b)):
                for w in range(z):
                    rows.append(([(e[5], 1) for e in es if e[ax] == w] or [(0, 0)], -np.inf, 1))
            rows.append(([(e[5], 1) for e in es] or [(0, 0)], (want or {}).get(k, 0), a - (k == "L")))
            for e in es:
                cost[e[5]] = -1 + weight * e[3]
        if need:
            rows.append(([(e[5], 1) for e in edges], need, np.inf))
        R, C, V, lo, hi = [], [], [], [], []
        for it, a, b in rows:
            for v, q in it:
                R.append(len(lo))
                C.append(v)
                V.append(q)
            lo.append(a)
            hi.append(b)
        A = sp.csr_matrix((V, (R, C)), shape=(len(lo), var))
        integ = np.ones(var)
        integ[n : 2 * n] = 0
        b0, b1 = np.zeros(var), np.ones(var)
        for i in force:
            b0[i] = 1
        for i in off:
            b1[i] = 0
        s = milp(cost[:var], constraints=LinearConstraint(A, lo, hi), integrality=integ, bounds=Bounds(b0, b1), options={"time_limit": seconds, "mip_rel_gap": 0.002})
        self.status = s.status
        if s.x is None:
            return None
        got = {}
        for e in edges:
            if s.x[e[5]] > 0.5:
                got.setdefault(e[0], []).append(e[3])
        return [i for i in range(n) if s.x[i] > 0.5], s.x[n : 2 * n] * self.t**2, got, float(s.fun), float(s.mip_dual_bound)

    def later(self, on):
        """Least degree of a product in F_j for every field without one in the list, over all degrees: {field: vevs}."""
        out = {}
        s = set(on)
        for j in range(self.n):
            have = [q for q in self.f.get(j, {}) if set(q) <= s]
            if not have:
                k = cp.first(self.ct.m, self.ct.neu[on], [int(self.ct.neu[j])])
                if k != "never":
                    out[j] = k
        return out


def main(labels, terms, masses, out, most, top, low, t, seconds, need=0):
    ct = model(labels)
    nm = [ct.m.c.name[j] for j in ct.neu]
    names, W = pickle.load(open(terms, "rb"))
    assert names == nm
    p = Programme(ct, W, pickle.load(open(masses, "rb")), int(most), int(top), int(low), float(t))
    t0 = time.time()
    r = p.solve(float(seconds), int(need))
    if r is None:
        print("none" if p.status == 2 else "time", f"{time.time() - t0:.0f} s")
        return
    on = r[0]
    rec = {"K": int(most), "top": int(top), "low": int(low), "T": float(t), "on": [nm[i] for i in on], "size": [float(r[1][i]) for i in on], "vevs of the masses": r[2], "pairs": sum(map(len, r[2].values())), "bound": r[4], "value": r[3],
           "U(1) left": ct.leftover(on), "later": {nm[j]: k for j, k in p.later(on).items()}}
    print(json.dumps(rec), f"{time.time() - t0:.0f} s", flush=True)
    with open(out, "a") as h:
        h.write(json.dumps(rec) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
