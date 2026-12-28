# ruff: noqa: E501, E741
r"""Which plane does each quark mass term choose?  (task origin-16)

Representatives of V, a, b with V.a, V.b, a.b whole, a.a and b.b even, V.V = 2/3 mod 2: then every extra phase is gone and a twisted state of weight p at the point (f1, f2, f3) has
    r = (f1 p.a, f2 p.b, 0) + (1/3 in the plane of its oscillator),   p.V + r1 + r2 + r3 = 0 mod 1.
r_i is the charge under the turn of the plane i alone, an exact symmetry of a torus made of three planes.
Q_i (planes) x three twisted fields: one derivative of plane i, so r(1) + r(2) + r(3) = 1/3 e_i.  At most ONE plane i per choice of fields.  Without oscillators the plane without a line (i = 3) never appears.
With one more plane field H_k (order 5): 1/3 (e_i + e_k), symmetric in i and k.
terms(...): the planes chosen by all neutral products of a (3, 2) of the planes, a field A, a field B and Standard Model singlets.
"""

import itertools
from collections import defaultdict

import numpy as np
import origin2_weights as ow
import wminus_charges as C
import wminus_flags as W

SMALL = ow.e8_vectors(4) / 2


def model(e):
    return np.c_[np.array([C.vec(x) for x in e["v,a,b"]]), W.ALL[list(e["second"])] @ C.SIMPLE]


def shifts():
    z = np.zeros(8)
    yield np.zeros(16)
    for x in SMALL[1:]:
        yield np.r_[x, z]
        yield np.r_[z, x]
    for x in SMALL[1:241]:
        for y in SMALL[1:241]:
            yield np.r_[x, y]


def whole(x):
    return abs(x - round(x)) < 1e-9


def normal(w):
    """V, a, b (divided by 3) moved by vectors of E8 + E8 to the representatives of the docstring."""
    V0, a0, b0 = w / 3
    V = next(V0 + s for s in shifts() if whole((((V0 + s) @ (V0 + s)) - 2 / 3) / 2))
    a = next(a0 + s for s in shifts() if whole(((a0 + s) @ (a0 + s)) / 2) and whole((a0 + s) @ V))
    b = next(b0 + s for s in shifts() if whole(((b0 + s) @ (b0 + s)) / 2) and whole((b0 + s) @ V) and whole((b0 + s) @ a))
    return V, a, b


def states(w):
    """weights, kind (0 plane, 1 point, 2 point with an oscillator), points (f1, f2), 3 r without the oscillator (whole numbers mod 3)."""
    V, a, b = normal(w)
    p, _, tw, f = C.raw(w)
    r = 3 * np.c_[f[:, 0] * (p @ a), f[:, 1] * (p @ b), np.zeros(len(p))]
    t = tw > 0
    assert np.abs(r[t] - np.rint(r[t])).max() < 1e-6
    r = np.rint(r).astype(int) % 3
    left = 3 * (p[t] @ V) + r[t].sum(1) + np.where(tw[t] == 2, 1, 0)
    assert np.abs(left / 3 - np.rint(left / 3)).max() < 1e-6, "sum rule p.V + r = 0"
    return p, tw, f, r


def key(x):
    return tuple(np.rint(6 * x).astype(int).tolist())


def planes_of(r, osc):
    """Planes i with r + (oscillator planes) = e_i mod 3; osc = number of oscillators, each in any plane."""
    out = set()
    for ks in itertools.combinations_with_replacement(range(3), osc):
        z = np.array(r)
        for k in ks:
            z[k] += 1
        z %= 3
        if z.sum() == 1:
            out.add((int(np.argmax(z)), osc))
    return out


def quartic(p, tw, f, r, Q, A, B, S):
    """{(plane, oscillators)} -> [(i_A, i_B, i_S)] for Q (planes) A B S at the points, one member of each colour and weak multiplet: Q weight fixed."""
    at = defaultdict(list)
    for s in S:
        if tw[s]:
            at[key(p[s]), *f[s].tolist()].append(s)
    out = defaultdict(list)
    for i in A:
        if not tw[i]:
            continue
        for j in B:
            if not tw[j]:
                continue
            g = (-f[i] - f[j]) % 3
            for s in at.get((key(-Q - p[i] - p[j]), *g.tolist()), ()):
                osc = int((tw[i] == 2) + (tw[j] == 2) + (tw[s] == 2))
                for z in planes_of((r[i] + r[j] + r[s]) % 3, osc):
                    out[z].append((i, j, s))
    return out
