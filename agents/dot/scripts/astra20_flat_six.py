"""Exact R474 support avoiding known F sources through sextic order."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import lcm

import numpy as np
import sympy as sp
from astra20_flat_support import sources
from astra20_mass_screen import A, T, charge_key, full_singlets, rank_bound
from astra20_positive_insertions import sextic_graph
from sympy.matrices.normalforms import hermite_normal_form

# Static witness. The checker uses no MILP tolerance or search assumption.
SUPPORT = (0, 3, 5, 23, 24, 26, 27, 30, 34, 36, 44, 46, 50, 51, 54, 59, 61, 63, 66, 68, 72)
NORMS = (20, 3, 2, 2, 2, 5, 18, 2, 2, 2, 22, 22, 2, 26, 2, 24, 2, 2, 2, 2, 2)


def selected_screen(pos, neg, vevs):
    def r(a):
        return F(a[2][0]) / 3 - F(a[2][2])

    mod = lcm(3, *(r(a).denominator for a in pos + neg + vevs))

    # Saturation at fixed charge+twist is not used: both moduli are columns.
    def solver(cols):
        h = hermite_normal_form(sp.Matrix(cols).T)
        rs = list(h.T.rref()[1])
        inv = h[rs, :].inv()

        @cache
        def ok(key):
            v = sp.Matrix(key)
            d = inv * v[rs, :]
            return all(q.is_integer for q in d) and h * d == v

        return ok

    twist = solver([a[0] + (a[1],) for a in vevs] + [(0,) * 24 + (6,)])
    abelian = solver(
        [a[0] + (a[1], int(mod * r(a))) for a in vevs] + [(0,) * 24 + (6, 0), (0,) * 25 + (mod,)]
    )
    assert any(a[1] not in (0, 3) for a in vevs)
    assert all(a[1] != 3 for a in vevs)

    def allows(a, b):
        w, t = charge_key(a, b)
        target = tuple(-q for q in w) + (-t % 6,)
        if 3 in (a[1], b[1]):
            return twist(target)
        return abelian(target + (int(mod * (F(1, 3) - r(a) - r(b))),))

    return mod, rank_bound(np.array([[allows(a, b) for b in neg] for a in pos]))


def check():
    y, singlets = full_singlets()
    pos, neg, neutrals = [
        sorted(k for k, n in singlets.items() for _ in range(n) if T.charge(k[0], y) == charge)
        for charge in (F(1, 2), -F(1, 2), 0)
    ]
    assert tuple(map(len, (pos, neg, neutrals))) == (41, 41, 73)
    vevs = [neutrals[i] for i in SUPPORT]
    assert len(vevs) == len(set(vevs)) == len(NORMS) == 21 and min(NORMS) > 0
    assert all(
        sum(n * q for n, q in zip(NORMS, row, strict=True)) == 0
        for row in zip(*(v[0] for v in vevs), strict=True)
    )
    _, facs = A.setup_point((0, 0, 0, 1, 0, 0), ((0, 1, 2, 0), (0, 2, 0, 0, 0, 0), (0,) * 6))
    roots = {tuple(map(int, root)) for f in facs for a in f.pos for root in (a, -a)}
    for a, b in combinations(vevs, 2):
        if a[1:] == b[1:]:
            assert tuple(x - z for x, z in zip(a[0], b[0], strict=True)) not in roots
    print("full canonical D: support, sum of squared magnitudes", len(vevs), sum(NORMS))
    census = [sources(neutrals, vevs, n) for n in (2, 3, 4, 5)]
    assert census == [(0, 0, 0)] * 3 + [(8, 0, 0)]
    print("source candidates (charge/twist, plus R, zero-momentum batches):", census)
    assert selected_screen(pos, neg, vevs) == (9, (985, 41))
    print("lattice graph (edges, rank):", (985, 41))
    graphs = sextic_graph(pos, neg, vevs, baseline=False, max_insertions=7)
    assert graphs[-3:] == [[(185, 27), (163, 25)], [(277, 39), (251, 37)], [(302, 39), (270, 37)]]
    print("degrees seven through nine:", graphs[-3:])


if __name__ == "__main__":
    check()
