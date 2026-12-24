"""Finite exact all-order completion in pointed cones of arbitrary nullity."""

from collections import Counter
from itertools import combinations, product
from math import floor, lcm

import numpy as np
import sympy as sp
from opus_model_b_higher import Search
from opus_model_b_strict_vac import VEVS as STRICT
from opus_model_b_top_support import VEVS as TOP
from opus_model_b_vacuum_audit import root_pairs
from opus_model_b_yukawa import F, S, add, dot, f5, f6, lift
from scipy.optimize import linprog

from strings4d import front_a8 as a8


def compositions(n, d):
    """All d-tuples of nonnegative integers of sum at most n."""
    if d == 0:
        yield ()
    else:
        for j in range(n+1):
            for tail in compositions(n-j, d-1):
                yield (j, *tail)


class PointedCone:
    def __init__(self, st, v, separator=None):
        self.st, self.v = st, tuple(v)
        m = sp.Matrix([st[i][1] for i in v]).T
        self.piv = piv = list(m.rref()[1])
        self.free = free = [j for j in range(len(v)) if j not in piv]
        base = m[:, piv]
        rows = list(base.T.rref()[1])
        inv = base[rows, :].inv()
        targets = sp.Matrix([[-sp.Rational(x) for x in w] for _, w, _ in st]).T
        sol = inv*targets[rows, :]
        res = base*sol-targets
        trans = inv*m[rows, free]
        # LP only discovers a certificate; every inequality is then checked
        # exactly with rational arithmetic before making an exclusion.
        if separator is None:
            fit = linprog(np.zeros(28), A_ub=-np.array(m.T, float),
                          b_ub=-np.ones(len(v)), bounds=[(None, None)]*28, method="highs")
            if not fit.success:
                raise ValueError("no separating functional found")
            separator = tuple(F(float(x)).limit_denominator(10000) for x in fit.x)
        self.separator = y = tuple(separator)
        margin = min(dot(y, st[i][1]) for i in v)
        if margin <= 0:
            raise ValueError("invalid rational separating functional")
        self.margin = margin
        self.yn = [-dot(y, w)/margin for _, w, _ in st]
        self.den = den = lcm(*(int(z.q) for z in sol), *(int(z.q) for z in trans))
        self.freecols = [tuple(int(z*den) for z in trans[:, j]) for j in range(len(free))]
        self.coords = [tuple(int(sol[i, j]*den) for i in range(len(piv)))
                       for j in range(len(st))]
        self.residual = [tuple(res[:, j]) for j in range(len(st))]

    def completions(self, fixed):
        if any(add(*(self.residual[i] for i in fixed))):
            return
        bound = floor(sum(self.yn[i] for i in fixed))
        if bound < 0:
            return
        rhs = add(*(self.coords[i] for i in fixed))
        for fs in compositions(bound, len(self.free)):
            v0 = tuple(rhs[a]-sum(c[a]*x for c, x in zip(self.freecols, fs, strict=True))
                       for a in range(len(self.piv)))
            if any(x < 0 or x % self.den for x in v0):
                continue
            mi = [0]*len(self.v)
            for a, p in zip(v0, self.piv, strict=True):
                mi[p] = a//self.den
            for a, p in zip(fs, self.free, strict=True):
                mi[p] = a
            assert sum(mi) <= bound
            yield tuple(mi)


def verify(data, s):
    st = list(data)
    for v in (STRICT, TOP):
        c = PointedCone(st, v)
        assert len(c.free) == 1
        assert not any(list(c.completions((j,))) for j in range(len(st)))
    # An explicit D-flat rank-14, nullity-2 support, not handled by the
    # one-dimensional segment method. Check low-degree enumeration directly.
    v = tuple(sorted((*STRICT, 9)))
    c = PointedCone(st, v)
    assert len(c.free) == 2
    t, d = f6.MODEL_B
    roots = {r for rs in f6.gauge_factors("diagonal", f6.a5_of(t), d).values() for r in rs}
    assert not root_pairs(st, data, v, roots)
    ds = (1, 79, 2, 2, 6, 2, 1, 2, 3, 19, 12, 13, 38, 7, 6, 6)
    assert sp.Matrix([st[i][1] for i in v]).T*sp.Matrix(ds) == -sp.Matrix(
        a8.anomalous_direction(st, s))
    found = Counter()
    low = set()
    for j in range(len(st)):
        for mi in c.completions((j,)):
            ix = (j, *(i for i, n in zip(v, mi, strict=True) for _ in range(n)))
            assert not any(add(*(st[i][1] for i in ix)))
            found[len(ix), sum(st[i][0] for i in ix) % 6] += 1
            if len(ix) <= 5:
                low.add((j, mi))
    brute = set()
    weights = {}
    for j, (_, wj, _) in enumerate(st):
        weights.setdefault(tuple(-x for x in wj), []).append(j)
    for n in range(5):
        for batch in combinations(range(len(v)+n-1), n):
            mi = [0]*len(v)
            for a, b in enumerate(batch):
                mi[b-a] += 1
            w = tuple(sum(c*st[i][1][a] for c, i in zip(mi, v, strict=True))
                      for a in range(28))
            for j in weights.get(w, ()):
                brute.add((j, tuple(mi)))
    assert low == brute
    assert not found
    # Actual supersymmetric vector-like u mass without W or R-breaking spurion.
    q = Search(data, s, f6.a5_of(t))
    ph = [a8._fr((dot(data[x][:3], S[:3])-(x[2][1]+s[1])/3) % 1) for x in st]
    a = a8.states_with(st, ph, a8.LAB["u"])
    k0 = a8.sm_component(st[a[0]][1])
    a = [i for i in a if a8.sm_component(st[i][1]) == k0]
    b = a8.states_with(st, ph, (-1, False, F(-2, 3)), comp=a8.neg_component(k0))
    def allowed(fixed):
        for mi in c.completions(fixed):
            ix = (*fixed, *(i for i, n in zip(v, mi, strict=True) for _ in range(n)))
            if len(ix) < 3 or sum(st[i][0] for i in ix) % 6:
                continue
            if sum(ph[i] for i in ix) % 1 != a8.PHI_W:
                continue
            if q.screen(tuple(sorted(q.types[i] for i in ix))) == "allowed":
                yield ix
    umass = [ix for i, j in product(a, b) for ix in allowed((i, j))]
    assert umass == [(166, 73, 9)]
    # Independent global count with all 75 singlets available: through
    # degree five the u graph has only one row for three mirror columns
    # and one column for the other six rows.
    per_degree = {}
    for n in range(3, 6):
        nv = n-2
        left, right = q.index(nv//2), q.index(nv-nv//2)
        edges = Counter()
        for i, j in product(a, b):
            target = (-q.pack[i]-q.pack[j], (-q.sec[i]-q.sec[j]) % 6)
            for (p, h), aa in left.items():
                for bb in right.get((target[0]-p, (target[1]-h) % 6), []):
                    for xx in aa:
                        if xx and bb and xx[-1] > bb[0]:
                            continue
                        ix = (i, j, *xx, *bb)
                        if sum(ph[z] for z in ix) % 1 != a8.PHI_W:
                            continue
                        if q.screen(tuple(sorted(q.types[z] for z in ix))) == "allowed":
                            edges[i, j] += 1
        per_degree[n] = edges
    assert per_degree == {
        3: {(166, 73): 1, (166, 76): 1, (166, 81): 1},
        4: {(39, 31): 9, (51, 31): 9, (58, 31): 9},
        5: {(163, 31): 18, (168, 31): 18, (171, 31): 18},
    }
    # Even if every degree <= 5 candidate is nonzero, rank <= 2.

    # At cubic order no PCO or integration: the unique momentum-balanced
    # block is a nonzero exponential correlator, up to normalization.
    assert len(list(q.blocks(umass[0]))) == 1
    assert [ix for i in (23, 26, 36, 287) for ix in allowed((8, i))] == [
        (8, 287, 50, 233),
    ]
    assert sp.Matrix([st[i][1] for i in v]).rank() == 14
    assert a8.fractional_states(v, st, ph) == (54, 0)
    assert {k: len(rs) for k, rs in a8.unbroken_roots(v, st).items()} == {
        "A5@b2": 6, "A2@b3": 6, "A2@b4": 0, "A2@D4": 0,
    }
    print("Physical u-pair cubic", umass, "Q-pair quartic unchanged")
    print("Nullity 2, gauge-only F completions by (degree, twist):", found)
    return found


def check():
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    orb = f5.shift_model("diagonal", a5, d)
    data, s = lift(orb, f5.fa.spectrum(orb), a5, d)
    verify(data, s)


if __name__ == "__main__":
    check()
