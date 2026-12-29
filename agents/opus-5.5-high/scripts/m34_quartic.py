# ruff: noqa: E501, E741
"""Exact four-field coefficients of M34 in the copy basis with one plane for each picture change, against the selection rule of m34_orders (task m34-base).

Run: python m34_quartic.py       (two minutes)
"""

import itertools
import sys
from collections import Counter

import numpy as np

sys.argv = [sys.argv[0], "/dev/null"]
from m30_fine import FineQ  # noqa: E402
from m34_engine import load, stored  # noqa: E402
from m34_orders import Terms, fields, neutral  # noqa: E402

if __name__ == "__main__":
    s, odd = load()
    M, _, perm, _ = stored(s)
    FineQ.M, FineQ.perm = M, perm
    Q = FineQ(s, 0)
    on = neutral(s, odd)
    T = Terms(s, on, 3)
    f = lambda n, p: fields(s, n, odd, p)                                 # noqa: E731
    groups = {"four neutral fields": [t for t in itertools.combinations_with_replacement(on, 4)]}
    for nm, A, B in (("mu", f("Hu", 0), f("Hd", 0)), ("d pairs, even", f("d", 0), f("~d", 0)), ("d pairs, odd", f("d", 1), f("~d", 1)), ("e pairs", f("e", 0), f("~e", 0)), ("hypercharge 1/6 pairs", fields(s, "x"), fields(s, "~x"))):
        groups[nm] = [(a, b, *c) for a in A for b in B for c in itertools.combinations_with_replacement(on, 2)]
    for nm, l in groups.items():
        l = [t for t in l if np.abs(s.P[list(t)].sum(0)).max() < 1e-6]
        rule, exact, pole, size = set(), set(), set(), Counter()
        for t in l:
            if t[2:] and tuple(sorted(t[2:])) in T.coupled(t[:2], 2, lo=2).get(2, []):
                rule.add(t)
            v, p = Q.lam(*t)
            if p:
                pole.add(t)
            elif abs(v) > 1e-9:
                exact.add(t)
                size[round(abs(v), 3)] += 1
        print(nm, "neutral products", len(l), "rule", len(rule), "exact not zero", len(exact), "massless exchange", len(pole), "exact inside the rule", exact <= rule, "rule without exact or pole", sorted(rule - exact - pole)[:5], "sizes", dict(size), flush=True)
