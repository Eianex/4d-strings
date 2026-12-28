# ruff: noqa: E501
r"""Products of any degree at one point of m15-balance, the point kept fixed (m15_flavour_deep.py with one more rule: products with a coefficient that is exactly zero are left out, when they have at most two twist fields).

Run: python FILE LABELS.pkl TERMS_CLEAN.pkl FIELDS.pkl CACHE.json POINT.pkl OUT.pkl NAMES SLACK
"""

import pickle
import sys

import m15_flavour as mf
import m15_flavour_deep as md
import numpy as np
from m15_balance_zero import Test


class Deep(md.Deep):
    def __init__(self, labels, d, fields, cache):
        super().__init__(labels, d)
        self.test, plain, self.zero = Test(fields, labels, cache), self.p.t.ok, 0
        name = self.p.t.c.name

        def ok(g):
            if not plain(g):
                return False
            k = len(self.now)
            q = self.test.parts(" ".join(name[j] for j in g[:k]), " ".join(name[j] for j in g[k:]))
            z = q is not None and len(g) <= 14 and self.test.rule(q) == "zero"
            self.zero += z
            return not z

        self.p.t.ok = ok

    def largest(self, tag, x, near):
        self.now = self.d.fields[tag]
        return super().largest(tag, x, near)


def main(labels, terms, fields, cache, point, out, names, slack="5"):
    d, b = mf.Data(terms), pickle.load(open(point, "rb"))
    x, names, D = b[1], names.split(","), Deep(labels, d, fields, cache)
    show = lambda v: (round(v[0], 3), {k: round(y, 2) for k, y in v[2].items() if y > 1e-3})  # noqa: E731
    print("before", show(mf.value(d, x, names, slack=float(slack))), flush=True)
    new = D.every(x, near=float(np.log(5)), kinds=("F", "mass", "Y", "T") if {"proton", "up2", "down2"} & set(names) else ("F", "mass"))
    v = mf.value(d, x, names, slack=float(slack))
    print("same point with", new, "left out as exact zeros", D.zero, ":", show(v), flush=True)
    b = mf.descend(d, x, names, steps=30, radius=0.7, slack=float(slack))
    print("moved:", show(b), "largest change of ln v above 0.01:", round(float(np.abs(b[1] - x)[x > np.log(0.01)].max()), 2), flush=True)
    pickle.dump({"same point": v[0], "moved": b, "e": d.e, "c": d.c}, open(out, "wb"))


if __name__ == "__main__":
    main(*sys.argv[1:])
