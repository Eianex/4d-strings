"""Charge classes and conditions shared by the integer programs over the vev sets of 28:684."""

import itertools

import numpy as np

NEED = {"Q": ("Q", "Qc", 3), "u": ("u", "uc", 4), "d": ("d", "dc", 10), "L": ("L", "Lc", 11),
        "e": ("e", "ec", 5), "octet": ("octet", "octet", 1), "triplet": ("triplet", "triplet", 3)}
# class of Q and of u in the cubic coupling of each H_u: one member must stay out of the mass
# matching, or the light quarks have no component in the top coupling
TOP = {155: ((1, 3), (8, 10)), 156: ((0, 2), (7, 9)), 157: ((1, 3), (6,)), 158: ((1, 3), (6,))}
TIE = (73, 82, 92, 111)
BOX, XMAX, XMIN, LMAX = 60., 400., .05, 30.


def classes(p, idx):
    """Distinct charges of the pieces idx: [(charge, members)]."""
    out = {}
    for i in idx:
        out.setdefault(tuple(p.iq[i]), []).append(int(i))
    return [(np.array(k) / p.den, v) for k, v in out.items()]


def vevs(p, mode):
    """Charge classes that vevs can have. Holomorphic terms see the SU(5) fields only through SU(5)
    invariants, and D = 0 of SU(5) too (closed orbits), so for `sm` the charged fields enter as the
    generators of their invariants: A B, 10 B B and 10 10 A, with A = 13, 20 and B = 59, 60, 65
    (one 10, two A, three B). Each has its own switch: a relaxation, so a negative stays valid."""
    c5 = p.su5()
    s = classes(p, [i for i in p.of("1") if not c5[i]])
    if mode == "su5":
        return s
    ten, a, b, c = [[i for i in p.of("1") if p.mult[i] in m] for m in ((6,), (13,), (59,), (65,))]
    big = p.f.roots[p.big]
    for parts in ((a, b), (a, c), (ten, b, b), (ten, b, c), (ten, ten, a)):
        got = {tuple(sum(p.iq[i] for i in t)) for t in itertools.product(*parts)
               if np.abs(sum(p.w[i] for i in t) @ big.T).max() < 1e-6}
        assert len(got) == 1
        s.append((np.array(got.pop()) / p.den, [-int(p.mult[t[0]]) for t in parts]))
    return s
