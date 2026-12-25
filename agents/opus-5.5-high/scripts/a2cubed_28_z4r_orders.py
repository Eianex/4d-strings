# ruff: noqa: E501
r"""Lowest order of every pair mass and rank of the mass matrices at any order, by integer programmes (task a2cubed-28-z4r).

min sum n_s with sum n_s label(s) + labels(fields) = label(W) (free part exact, torsion mod 6), H-momentum m_i >= 0, n_s >= 0
integer. This is a lower bound on the order; infeasible = forbidden at every order in the set.
Run: python FILE LAB.pkl TERMS.pkl HC [VEVS as json]
"""

import json
import pickle
import sys
import time

import a2cubed_28_challenge_rules as cr
import numpy as np
from a2cubed_28_z4r_masses import Set, match
from scipy.optimize import Bounds, LinearConstraint, milp


class Order:
    def __init__(self, lab, S, on=None):
        d = pickle.load(open(lab, "rb"))
        self.f, self.t, self.mod = d["free"], d["tor"], d["mod"]
        self.S, self.on = S, list(on or S.on)
        n = len(self.on)
        A = np.vstack([self.f[self.on].T, self.t[self.on].T]).astype(float)
        ext = np.zeros((len(A), len(self.mod)))
        for k, m in enumerate(self.mod):
            ext[self.f.shape[1] + k, k] = -m
        self.A = np.hstack([A, ext])
        self.R = np.hstack([S.sp.r[self.on].T.astype(float), np.zeros((3, len(self.mod)))])
        self.n = n
        self.cache = {}

    def lowest(self, ids, top=40):
        if (sum(int(self.S.z[i]) for i in ids) - self.S.E // 2) % self.S.E:
            return None
        b = np.r_[self.f[-1] - self.f[list(ids)].sum(0), self.t[-1] - self.t[list(ids)].sum(0)].astype(float)
        r = 6.0 - self.S.sp.r[list(ids)].sum(0)
        key = (*b, *r)
        if key not in self.cache:
            k = len(self.mod)
            z = milp(np.r_[np.ones(self.n), np.zeros(k)], integrality=np.ones(self.n + k),
                     bounds=Bounds(np.r_[np.zeros(self.n), -200 * np.ones(k)], np.r_[np.full(self.n, 30.0), 200 * np.ones(k)]),
                     constraints=[LinearConstraint(self.A, b, b), LinearConstraint(self.R, r, np.inf),
                                  LinearConstraint(np.r_[np.ones(self.n), np.zeros(k)][None], max(0, 3 - len(ids)), top)], options={"time_limit": 20})
            self.cache[key] = int(round(z.fun)) if z.success else ("?" if z.status == 1 else None)
        return self.cache[key]


def main(lab, terms, hc, vevs=None):
    t0 = time.time()
    S = Set(lab, terms, hc, json.loads(vevs) if vevs else None, 1)
    order = Order(lab, S)
    ph = lambda i: f"{int(S.z[i]) * 4 / S.E:g}"  # noqa: E731
    print("F equations: lowest number of vevs", {x: order.lowest((x,)) for x in S.d["n2"]}, round(time.time() - t0), "s", flush=True)
    for op in ("D d", "E e", "L H", "six", "W3"):
        a, b = ([i for _, i in r] for r in cr.rows(S.sp, op))
        m = {(i, j): o for i in a for j in b if (o := order.lowest((i, j))) is not None}
        assert "?" not in m.values()
        ks = sorted(set(m.values()))
        size = {k: match({c for c, o in m.items() if o <= k}, a, b)[0] for k in ks}
        _, back = match(set(m), a, b)
        print(op, len(a), "x", len(b), "rank up to order", size, "alone:", [(i, ph(i)) for i in a if i not in back.values()], [(j, ph(j)) for j in b if j not in back],
              round(time.time() - t0), "s", flush=True)
    q = lambda i, k: int(S.z[i]) * 4 == k * S.E  # noqa: E731
    for op, w in (("Q u H", (1, 1, 0)), ("Q d L", (1, 1, 0)), ("L L e", (1, 0, 1))):
        a, b, c = ([i for _, i in r if q(i, k)] for r, k in zip(cr.rows(S.sp, op), w, strict=True))
        tot = {}
        for h in c:
            m = {(i, j): o for i in a for j in b if (o := order.lowest((i, j, h))) is not None}
            for k, o in m.items():
                tot[k] = min(o, tot.get(k, 99))
            print(op, "Higgs", h, "rank up to order", {k: match({x for x, o in m.items() if o <= k}, a, b)[0] for k in sorted(set(m.values()))})
        print(op, "any mixture of the Higgs fields", {k: match({x for x, o in tot.items() if o <= k}, a, b)[0] for k in sorted(set(tot.values()))}, flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
