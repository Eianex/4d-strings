# ruff: noqa: E501
r"""Targeted test of m15-balance: the exact zeros of the rule, the convex bounds of the partners, and the stored points measured again.

Run: M15_X=10 python FILE FIELDS.pkl LABELS.pkl CACHE.json TERMS_CLEAN.pkl PARTNERS.json POINT.json
"""

import json
import sys

import m15_flavour as mf
import m15_flavour_bounds as mb
import numpy as np
from m15_balance_zero import Test


def main(fields, labels, cache, terms, partners, point):
    t = Test(fields, labels, cache)
    for a, v, zero in (("88.0", "41.0 68.0 80.0 103.0 104.0 113.0", 1), ("117.0", "41.0 80.0 87.0 100.0", 1), ("76.0 76.0", "13.0 13.0 80.0 80.0 87.0 87.0", 1),
                       ("88.0", "80.0 87.0", 0), ("88.0", "74.1 90.0", 0), ("117.0", "68.0 80.0", 0), ("117.0", "41.0 74.1 90.0 100.0", 0), ("76.0 76.0", "2.0 13.0 37.0 48.1 67.0 86.0", 0)):
        r = t(a, v, 40)
        assert (r[0] == "zero" or r[1] > 0) == bool(zero), (a, v, r)
    d = mf.Data(terms)
    w = lambda s: np.bincount([d.names.index(x) for x in s.split()], minlength=d.n)  # noqa: E731
    for f, rows in json.load(open(partners)).items():
        for r in rows[:4]:
            e = w(r["product"])
            k = np.flatnonzero((d.e["F", f] == e).all(1))
            assert len(k) == 1 and abs(mb.largest(d, e, 0.5)[0] + d.c["F", f][k[0]] - r["ln size at most"]) < 0.02, (f, r)
    for p in json.load(open(point))["points"]:
        x = np.array([p["l"][k] for k in d.names])
        assert np.abs(d.q @ np.exp(2 * x) - d.d0).max() < 1e-3, p["name"]
        assert x.max() <= np.log(0.5) + 1e-6
        v = mf.value(d, x, p["demands"], slack=5)
        assert abs(v[0] - p["violation, listed products"]) < 0.02, (p["name"], v[0])
        for f, b in p["balance"].items():
            y = np.sort(d.e["F", f] @ x + d.c["F", f])[::-1]
            assert y[0] - y[1] < np.log(5) + 0.05 and abs(y[0] - b[0][1]) < 0.02, (p["name"], f)
    print("ok")


if __name__ == "__main__":
    main(*sys.argv[1:])
