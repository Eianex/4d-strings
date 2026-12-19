# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
"""Centraliser roots of H in g on t' (exact): for each t'-weight lam != 0 of the roots of G, the
dimension of {X in span E_r (tc(r)=lam) : [X, h] = 0 for the generators h of H} (faithful rep)."""
import random
from collections import defaultdict
from fractions import Fraction as F
import test_rigid_vi_three as vt


def centraliser(e, hops):
    st = vt._data()[0]
    by = defaultdict(list)
    for r in vt._root_index():
        lam = e.tc(r)
        if any(lam):
            by[lam].append(r)
    out = {}
    for lam, rs in by.items():
        rows = {}
        for oi, op in enumerate(hops):
            for a, r in enumerate(rs):
                for q in st:
                    v = {q: F(1)}
                    for s, cf in op:
                        for q2, c in vt._E(s, vt._E(r, v)).items():
                            rows.setdefault((oi, q, q2), [F(0)] * len(rs))[a] += cf * c
                        for q2, c in vt._E(r, vt._E(s, v)).items():
                            rows.setdefault((oi, q, q2), [F(0)] * len(rs))[a] -= cf * c
        k = len(vt._nullspace(list(rows.values()), len(rs))) if rows else len(rs)
        if k:
            out[lam] = (k, rs)
    return out


def simple_roots(cc, D, seed=7):
    rnd = random.Random(seed)
    f = [F(rnd.randint(1, 10**6), 10**6) for _ in range(D)]
    pos = [lam for lam in cc if sum(a * b for a, b in zip(lam, f)) > 0]
    ps = set(pos)
    return [lam for lam in pos
            if not any(tuple(x - y for x, y in zip(lam, m)) in ps for m in pos if m != lam)]
