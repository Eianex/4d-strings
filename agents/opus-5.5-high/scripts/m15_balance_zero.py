# ruff: noqa: E501
r"""The cheap test of a coefficient of W before it is used (task m15-balance): is there an ordering of the fields (choice of pictures and fixed points) without any piece?  Then the coefficient is exactly zero, no integral.

A charged pair is written in components whose weights add up to zero (`parts`); the vertex of one component of a field that is not a singlet decides the whole invariant when there is only one invariant.
Run: python FILE FIELDS.pkl LABELS.pkl CACHE.json     (prints: product, degree, verdict of the rule, orderings without pieces / orderings, seconds)
"""

import sys
import time

import m15_exact_coefficients as mx

mx.register()
import m1_m4_vacuum as mv  # noqa: E402
import m12_higher as mh  # noqa: E402
import numpy as np  # noqa: E402
from generic_count_zeros import Rule  # noqa: E402

PRODUCTS = (("88.0", "80.0 87.0"), ("88.0", "74.1 90.0"), ("88.0", "41.0 68.0 80.0 103.0 104.0 113.0"), ("117.0", "41.0 80.0 87.0 100.0"), ("117.0", "41.0 74.1 90.0 100.0"),
            ("76.0 76.0", "13.0 13.0 80.0 80.0 87.0 87.0"), ("76.0 76.0", "13.0 13.0 74.1 80.0 87.0 90.0"), ("76.0 76.0", "13.0 13.0 74.1 74.1 90.0 90.0"), ("76.0 76.0", "2.0 13.0 56.1 74.1 99.1"), ("76.0 76.0", "2.0 13.0 37.0 48.1 67.0 86.0"),
            ("70.0", "8.0 9.0 68.0 80.0 87.0 111.1"), ("70.0", "8.0 9.0 68.0 74.1 90.0 111.1"))


class Test:
    def __init__(self, fields, labels, cache):
        self.rule, self.c = Rule(fields, cache), mv.Model(labels).c
        self.all = set(self.rule.at) | self.rule.osc

    def q(self, name):
        return np.array(self.c.q[self.c.name.index(name)])

    def parts(self, charged, vevs):
        """Charges of the fields, one of the charged ones moved to the weight that makes the product neutral (None: no such state)."""
        a, v = charged.split(), [tuple(self.q(x).tolist()) for x in vevs.split()]
        s = sum(self.q(x) for x in (*a, *vevs.split()))
        for i in range(len(a)):
            y = [tuple((self.q(x) - (s if j == i else 0)).tolist()) for j, x in enumerate(a)]
            if y[i] in self.all:
                return y + v
        return None

    def __call__(self, charged, vevs, most=400):
        t0, q = time.time(), self.parts(charged, vevs)
        if q is None:
            return "no component", 0, 0, 0.0
        verdict = self.rule(q)
        ids = tuple(sorted(self.rule.at[x][0] for x in q))
        n = [len(mh.pieces(self.rule.amp, o)) for o in mh.orders(self.rule.amp, ids, most)]
        return verdict, sum(x == 0 for x in n), len(n), time.time() - t0


if __name__ == "__main__":
    t = Test(*sys.argv[1:4])
    for a, v in PRODUCTS:
        r = t(a, v)
        print(f"{a} x {v} | degree {len(a.split()) + len(v.split())} | {r[0]} | {r[1]} of {r[2]} orderings empty | {r[3]:.2f} s", flush=True)
