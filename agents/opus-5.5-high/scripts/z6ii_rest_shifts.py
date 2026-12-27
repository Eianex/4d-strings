"""Shifts d of the exchange x = (nu, d | 1) of z6ii_rest_index.py: complete list for a lattice.

d in I/2 modulo I, with d^2 integer. d and d + y, y in P_I(L), give conjugate x (the same N = 4
quotient; the difference is a change of h by a phase that anticommutes, see the report), so the
orbits are taken on (I/2) / P_I(L) under the lattice automorphisms of e6_z6i_scan.generators.
Prints per class: size, whether the left rank stays 14, and the roots of the N = 4 quotient.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE [A | B]
"""

import sys
from collections import Counter

import e6_z6i_scan as sc
import numpy as np
import z6ii_rest_index as zr
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from strings4d import niemeier_e6 as ne

DIG = 2 ** np.arange(14)


def left_lattice():
    """Rows generating N(E6^4) in ambient coordinates."""
    return np.array(ne.niemeier_e6_basis().tolist(), float)


def projection(sp):
    """P_I(L) modulo I as F2 vectors: coordinates 2 y on the basis of I. L = vectors of N
    orthogonal to the plane K."""
    n = left_lattice()
    at = 12 if sp.case == "A" else 18
    k = np.zeros((2, 24))
    k[0, at + 1] = k[1, at + 3] = 1
    import sympy as sy

    from strings4d.leech import _int_row_reduce

    v = np.round(n @ sc.G24 @ k.T).astype(int)
    _, u, r = _int_row_reduce(sy.Matrix(v.tolist()).tolist())
    ker = np.array(u[r:], float) @ n
    assert np.abs(ker @ sc.G24 @ k.T).max() < 1e-9 and len(ker) == 22
    c = 2 * ker @ sp.co  # sp.co: ambient -> coordinates on I (projects)
    z = np.round(c).astype(int)
    assert np.abs(c - z).max() < 1e-6
    rows = []
    for x in z % 2:
        for t in rows:
            if x[np.flatnonzero(t)[0]]:
                x = (x + t) % 2
        if x.any():
            p = np.flatnonzero(x)[0]
            rows = [(t + x) % 2 if t[p] else t for t in rows]
            rows.append(x)
    return np.array(rows)


def classes(sp):
    """[(c, size)]: orbits of d = c . b / 2 on (I/2) / P_I(L), d^2 integer."""
    rad = projection(sp)
    piv = [int(np.flatnonzero(t)[0]) for t in rad]
    e = (np.arange(2**14)[:, None] // DIG) % 2

    def reduce(x):
        x = x % 2
        for t, p in zip(rad, piv, strict=True):
            x = (x + x[:, p : p + 1] * t) % 2
        return x @ DIG

    lab = reduce(e)
    for g in sp.gens:
        q = reduce(e @ g)
        m = coo_matrix((np.ones(2**14, np.int8), (lab, lab[q])), shape=(2**14,) * 2)
        lab = connected_components(m, directed=False)[1][lab]
        first = np.full(2**14, 2**14)
        np.minimum.at(first, lab, np.arange(2**14))
        lab = first[lab]
    g = np.round(sp.g).astype(int)
    out = []
    for r, n in zip(*np.unique(lab, return_counts=True), strict=True):
        if (e[r] @ g @ e[r]) % 4 == 0:
            out.append((e[r], int(n) // 2 ** len(rad)))
    return out, len(rad)


def main(cases="AB"):
    for case in cases:
        sp = sc.space(case)
        cl, k = classes(sp)
        print(case, "dim P_I(L)/I", k, "classes of d", len(cl), flush=True)
        for c, n in cl:
            m = zr.Model(case, c @ sp.b / 2, np.zeros(24))
            r, neutral = m.vectors()
            comp = Counter(f"{sc.label(*t[:2])}_{t[2]}" for t in sc.components(r))
            print(" ", c.tolist(), "size", n, "rank 14:", m.rank_kept(), "neutral", neutral,
                  "roots", len(r), dict(comp), flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
