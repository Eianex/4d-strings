# ruff: noqa: E501
r"""Can a Z4^R set of content 28 solve F = D = 0 at every order? Count with cones (task a2cubed-28-z4r).

For a subset S of the vevs, F_X can get a term at some order only if label(W) - label(X) is in the rational cone of the labels of S
(necessary; the lattice part is ignored, so the number of active equations is an upper bound at all orders).
Directions = |S| - 11, minus 2 if both members of a hidden doublet are on. Local search for active - directions <= 0,
with the mass ranks of a2cubed_28_z4r_sets as second score. The count is not a proof that a solution exists or not.
Run: python FILE LAB.pkl TABLE.pkl TERMS.pkl SECONDS SEED OUT.json
"""

import json
import pickle
import sys
import time

import numpy as np
from a2cubed_28_z4r_sets import Judge
from scipy.optimize import linprog


class Cone:
    def __init__(self, lab, J, n2):
        f = pickle.load(open(lab, "rb"))["free"].astype(float)
        self.J, self.n2 = J, n2
        self.f, self.w = f[J.d["on"]], {x: f[-1] - f[x] for x in n2}
        self.wit = {x: [] for x in n2}                        # witnesses: supports that feed X, covectors that forbid X

    def active(self, idx):
        s, out = set(idx.tolist()), []
        for x in self.n2:
            known = None
            for kind, z in self.wit[x]:
                if kind and z <= s:
                    known = True
                    break
                if not kind and (self.f[idx] @ z).min() > -1e-7:
                    known = False
                    break
            if known is None:
                r = linprog(np.ones(len(idx)), A_eq=self.f[idx].T, b_eq=self.w[x], bounds=(0, None), method="highs")
                known = r.status == 0
                if known:
                    self.wit[x].insert(0, (True, {int(i) for i in idx[r.x > 1e-9]}))
                else:                                          # Farkas covector: y.f >= 0 on S, y.w < 0
                    c = linprog(self.w[x], A_ub=-self.f[idx], b_ub=np.zeros(len(idx)), bounds=(-1, 1), method="highs")
                    assert c.fun < -1e-7
                    self.wit[x].insert(0, (False, c.x))
            if known:
                out.append(x)
        return out


def main(lab, tab, terms, seconds, seed, out):
    J, seconds, rng, t0 = Judge(tab), float(seconds), np.random.default_rng(int(seed)), time.time()
    C = Cone(lab, J, pickle.load(open(terms, "rb"))["n2"])
    mult = np.array(J.d["mult"])
    memo = {}

    def cost(on):
        k = tuple(sorted(on))
        if k not in memo:
            idx = np.array(k)
            a = C.active(idx)
            both = len(set(mult[idx].tolist())) < len(idx)
            free = len(idx) - 11 - 2 * both
            c, r = J.judge(on)
            miss = sum(r["missing"].values())
            memo[k] = 1.5 * max(0, len(a) - free) + miss + 0.01 * sum(v[1] for v in r["ranks, orders"].values()) + 0.5 * r["single"] + 0.5 * int(r["deficit"]), len(a) - free, len(a), miss, r
        return memo[k]

    on = set(range(J.n))
    c = cost(on)
    print("all on: excess of equations", c[1], "active", c[2], "missing", c[4]["missing"], flush=True)
    pool, steps = {}, 0
    while (t := time.time() - t0) < seconds:
        temp = 1.5 * (1 - (t % (seconds / 3)) / (seconds / 3)) + 0.05
        new = set(on)
        for i in rng.choice(J.n, rng.integers(1, 4), replace=False).tolist():
            new ^= {i}
        steps += 1
        if len(new) < 11 or not J.flat(np.array(sorted(new))):
            continue
        c1 = cost(new)
        if c1[0] < c[0] or rng.random() < np.exp((c[0] - c1[0]) / temp):
            on, c = new, c1
            pool[tuple(sorted(on))] = c
    print("steps", steps, "sets", len(pool), "least excess", min(x[1] for x in pool.values()))
    best = {}
    for s, x in pool.items():
        k = x[1]
        if k not in best or (x[3], x[0]) < (best[k][1][3], best[k][1][0]):
            best[k] = s, x
    for k in sorted(best):
        s, x = best[k]
        print("excess", k, "active", x[2], "vevs", len(s), "missing", x[4]["missing"], "single", x[4]["single"], "deficit", int(x[4]["deficit"]), [J.d["on"][i] for i in s])
    json.dump([[int(k), [int(J.d["on"][i]) for i in s], x[2], x[4]] for k, (s, x) in sorted(best.items())], open(out, "w"), default=int)


if __name__ == "__main__":
    main(*sys.argv[1:])
