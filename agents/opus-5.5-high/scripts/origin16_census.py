# ruff: noqa: E501, E741
r"""Three Q on the three planes, u anywhere: complete colour census of the symmetric Z3 orbifolds of E8 x E8 with at most two lines (task origin-16).

A model: six columns c_i = (V_i, a_i, b_i) of F_3^3 with sum 0 (colour, weak force and SU(6) inside the first E8) and an orbit of triples of the second E8 with the opposite products.  Let e = (1, 0, 0).
    Untwisted: Q_i if c_i = e, Qbar if -e;  antitriplet x_i + x_j if c_i + c_j = e, triplet if -e;  (3, 2) gauge boson if c_i = 0.  Twisted: read from the lattice.
No hypercharge is used.  Kept: net Q of the planes = 3 (one index), net Q of the points = 0.
Row: number of (3,2) bosons, gross twisted Q and Qbar pairs, antitriplets and triplets of the planes (in threes), antitriplets and triplets of the points, cubic top allowed.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE OUT.json
"""

import itertools
import json
import sys
from collections import Counter, defaultdict

import numpy as np
import origin3_quarks as qk
import wminus_all as AL
import wminus_census as S
import wminus_charges as C
import wminus_flags as W

E = (1, 0, 0)
COLS = list(itertools.product(range(3), repeat=3))
KIND = {(100, 0, 100): 0, (0, 100, 100): 1, (0, 100, 0): 2, (100, 0, 0): 3}          # Q, Qbar, antitriplet, triplet


def add(*c):
    return tuple(sum(x) % 3 for x in zip(*c, strict=True))


def firsts():
    """Multisets of six columns with sum 0 and net number of plane Q equal to one index (N = 3)."""
    for m in itertools.combinations_with_replacement(COLS, 6):
        if add(*m) == (0, 0, 0) and m.count(E) - m.count((2, 0, 0)) == 1:
            yield m


def planes(m):
    """(antitriplets, triplets) of the planes in threes, cubic top: Q_i with a pair {j, k} not containing i."""
    s = [add(m[i], m[j]) for i in range(6) for j in range(i)]
    top = any(m[i] == E and any(add(m[j], m[k]) == E for j in range(6) for k in range(j) if i not in (j, k)) for i in range(6))
    return s.count(E), s.count((2, 0, 0)), top


_side = {}


def side1(k):
    """class -> {norm: copies of (Q, Qbar, antitriplet, triplet)}"""
    if k not in _side:
        out = {}
        for n, c in S.side(k, 1).items():
            x = [0] * 4
            for t, y in c.items():
                if t[:3] in KIND:
                    x[KIND[t[:3]]] += y
            out[n] = x
        _side[k] = out
    return _side[k]


F9 = list(itertools.product(range(3), repeat=2))


def points(w1, w2):
    """Copies of (Q, Qbar, antitriplet, triplet) at the 27 points, and the number per (f1, f2)."""
    tot = np.zeros(4, int)
    for f in F9:
        a = side1(int(qk.label(w1[0] + f[0] * w1[1] + f[1] * w1[2])))
        b = S.side(int(qk.label(w2[0] + f[0] * w2[1] + f[1] * w2[2])), 0)
        for n1, x in a.items():
            for n2, m in b.items():
                mult = {12: 3, 6: 9}.get(n1 + n2)
                if mult:
                    tot += mult * m * np.array(x)
    return tot


if __name__ == "__main__":
    o = W.orbits()
    by = defaultdict(list)
    for t in o["triples"]:
        by[W.gram(t[:3])].append(t[:3])
    tab, keep, n = Counter(), [], 0
    for m in firsts():
        v, a, b = (tuple(int(c[k]) for c in m) for k in range(3))
        w1 = np.array([C.vec(x) for x in (v, a, b)])
        pu, pt, top = planes(m)
        for t in by[tuple(-x % 3 for x in AL.gram_first(w1))]:
            n += 1
            q, qb, u, d = (int(x) for x in points(w1, W.ALL[list(t)] @ C.SIMPLE))
            if q != qb:
                continue
            assert 3 * (pu - pt) + u - d == 6, "colour anomaly"
            r = (m.count((0, 0, 0)), q, m.count((2, 0, 0)), pu, pt, u, d, top)
            tab[r] += 1
            keep.append({"v,a,b": (v, a, b), "second": t, "row": r})
    print("models tried", n, "| three plane Q and nothing net at the points", len(keep))
    print("(3,2) bosons, Q pairs at points, Qbar on planes/3 | antitriplets, triplets on planes/3 | at points | cubic top : models")
    for r, c in sorted(tab.items()):
        print(r[:3], r[3:5], r[5:7], r[7], ":", c)
    json.dump(keep, open(sys.argv[1], "w"))
