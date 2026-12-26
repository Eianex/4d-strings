# ruff: noqa: E501
"""28:666 with the triality and an exact R symmetry (sets of m8_rsets.py): is there a subset, D = 0 and rank 15, on which no F equation
has exactly one product of vevs at ANY order? Complete tree as in m8_single.py; the second product is asked to an integer programme
(powers up to 40 per field). "Exactly one" means one minimal set of fields. Answers hold for every non-zero value of the coefficients.
Run: PYTHONPATH=<repo>/src:. python FILE RSETS.json OUT.jsonl SECONDS_PER_SET FIRST LAST
"""

import json
import sys
import time
from collections import Counter

import numpy as np
from m8_common import M8
from m8_exact_f import Search, Span
from scipy.optimize import Bounds, LinearConstraint, milp

TOP = 40


def another(m, s, t, cuts):
    """A minimal support (set of fields of s) of a product with label t that contains none of `cuts`; None when there is none."""
    a, n = m.x[s].astype(float), len(s)
    eq = np.zeros((17, 2 * n + 1))
    eq[:16, :n], eq[16, :n], eq[16, 2 * n] = a[:, 1:].T, a[:, 0], -3
    r = np.r_[np.array(t[1:], float), int(t[0]) % 3]
    c = [LinearConstraint(eq, r, r), LinearConstraint(np.c_[np.eye(n), -TOP * np.eye(n), np.zeros(n)], -np.inf, 0)]
    for k in cuts:
        v = np.array([float(i in k) for i in s])
        c.append(LinearConstraint(np.r_[np.zeros(n), v, 0], -np.inf, v.sum() - 1))
    z = milp(np.r_[np.full(n, 1e-3), np.ones(n), 0], constraints=c, integrality=np.ones(2 * n + 1), bounds=Bounds(np.r_[np.zeros(2 * n), -500], np.r_[np.full(n, TOP), np.ones(n), 500]), options={"time_limit": 60})
    if z.x is None:
        assert z.status == 2, z.message
        return None
    return frozenset(i for i, v in zip(s, z.x[:n], strict=True) if round(v) > 0)


class Tree:
    def __init__(self, m, n, b):
        self.m, self.n, self.b = m, n, b
        self.low = {i: [frozenset(n[k] for k in range(len(n)) if a >> k & 1) for a in v] for i, v in b.low.items()}

    def single(self, s):
        """The only product of some F equation, or None when every equation has none or at least two."""
        st, sp = set(s), Span(self.m.x[s])
        todo = []
        for i in self.n:
            v = [a for a in self.low[i] if a <= st]
            if len(v) < 2 and sp.has((self.m.w - self.m.x[i])[None])[0]:
                todo.append((-len(v), i, v))
        for _, i, v in sorted(todo, key=lambda z: z[:2]):
            t = self.m.w - self.m.x[i]
            self.st["programmes"] += 1
            if not v:
                a = another(self.m, s, t, [])
                if a is None:
                    continue
                v = [a]
            if another(self.m, s, t, v) is None:
                self.used.add((i, tuple(sorted(v[0]))))
                return v[0]
        return None

    def run(self, s, seconds):
        self.used, self.st, self.t0, self.seen, self.out, self.sec = set(), Counter(), time.time(), set(), [], seconds
        self.go(s, frozenset())
        return self.out, self.st

    def go(self, s, keep):
        self.st["nodes"] += 1
        if self.out:
            return
        if time.time() - self.t0 > self.sec:
            self.st["out of time"] = 1
            return
        s = self.b.flat(s)
        if not s or not keep <= set(s) or 38 not in s or not {22, 24} & set(s) or (tuple(s), keep) in self.seen:
            return
        self.seen.add((tuple(s), keep))
        a = self.single(s)
        if a is None:
            self.out.append(s)
            return
        done = set(keep)
        for i in sorted(a - keep):
            self.go([j for j in s if j != i], frozenset(done))
            done.add(i)


if __name__ == "__main__":
    m = M8()
    n = m.neutral(m.kept[0])
    tree = Tree(m, n, Search(m, n, 1e9, 99, deg=6))
    res, t0 = Counter(), time.time()
    with open(sys.argv[2], "a") as h:
        for k, s in enumerate(json.load(open(sys.argv[1]))[int(sys.argv[4]):int(sys.argv[5])]):
            out, st = tree.run(s, float(sys.argv[3]))
            v = "survives" if out else "undecided" if st["out of time"] else "none"
            res[v] += 1
            h.write(json.dumps({"set": s, "verdict": v, "vevs": out, "missing": tree.b.missing(out[0]) if out else None, "single equations used": sorted(tree.used), "nodes": st["nodes"], "programmes": st["programmes"]}) + "\n")
            h.flush()
            if out or k % 50 == 49:
                print(k, dict(res), round(time.time() - t0), "s", out and (len(out[0]), out[0], tree.b.missing(out[0])), flush=True)
    print("done", dict(res), round(time.time() - t0), "s")
