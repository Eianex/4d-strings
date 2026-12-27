"""Can a Scherk-Schwarz shift along plane 3 break supersymmetry and keep the families? (R6045)

The orbifold is divided by g' = (symmetry of the 6D R-type) x (translation d of the plane-3 torus),
with t d = -d for the twist t. The pairs of sectors that involve only g' and even powers of t see
a fixed torus and give no chirality. A pure translation has no fixed point, so mixed pairs vanish.
1. g' = (-1)^F x (gauge shift c) x d, order 2. The two classes of reflections are t and t g', and
   t g' is the twist with the opposite GSO projection, hence the opposite 4D chirality:
       index = (index(h) - index(h + c)) / 2,   2 c in I*.
   Both h and h + c must be admissible shifts. `torsion`: in the seven orbits the admissible
   shifts differ by classes of order 1 or 3 in Q I / I*. So c is in I*. The conclusion drawn
   from this, that the two terms cancel and the theory is not chiral, is refuted (R6085): half
   a period does not exchange the fixed points in the seven orbits. The lists are right.
2. Other g' that commute with t^2 act on the right lattice of t^2 (rank 4, planes 1 and 2) by an
   isometry x. The gravitini feel only the SU(2)_R part, and t x t^-1 = x^-1 is needed. `right`
   lists the isometries with x + x^-1 scalar (pure SU(2)_R, including -1): order, relation with t
   and action on the discriminant group (nontrivial = x must also act on the gauge lattice).
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_scherk_schwarz.py
"""

import itertools
import json
from collections import Counter

import e6_orbit_spectra as es
import numpy as np
import sympy as sp
from e6_orbit_toral import toralise
from e6_thresholds import null

from strings4d import z6ii_chirality as zc


def torsion(m):
    """(number of admissible classes, orders of their differences in Q I / I*)"""
    keys = list(zc.shift_cosets(m))
    return len(keys), {int(sp.ilcm(*(sp.Rational(a - b).q for a, b in zip(x, y, strict=True))))
                       for x, y in itertools.combinations(keys, 2)}


def isometries(b):
    """All integer x with x b x^T = b (b positive definite, rank 4)."""
    box = [np.array(v) for v in itertools.product(range(-3, 4), repeat=4)]
    inv = np.linalg.inv(b)
    assert all(int((b[i, i] * inv[j, j]) ** .5 + 1e-9) <= 3 for i in range(4) for j in range(4))
    out = []

    def grow(rows):
        i = len(rows)
        if i == 4:
            out.append(np.array(rows))
            return
        for v in box:
            if v @ b @ v == b[i, i] and all(v @ b @ rows[j] == b[i, j] for j in range(i)):
                grow([*rows, v])
    grow([])
    return out


def right(m):
    """(det, |Aut|, {(order, commutes with t, inverted by t, trivial on discriminant): number})"""
    a, gram = toralise(m)[0], m.gram
    a = sp.Matrix(a)
    k = null(a**4 + a**2 + sp.eye(a.rows))
    g = k * gram * k.T
    t = np.array((k * a * gram * k.T * g.inv()).tolist(), int)
    b = np.array((-g).tolist(), int)
    auts, one, bi, found = isometries(b), np.eye(4, dtype=int), np.linalg.inv(b), Counter()
    for x in auts:
        xi = np.round(np.linalg.inv(x)).astype(int)
        s = x + xi
        if (s != s[0, 0] * one).any() or (x @ t @ t != t @ t @ x).any():
            continue
        y, n = x, 1
        while (y != one).any():
            y, n = y @ x, n + 1
        d = bi @ (x - one)
        found[n, bool((t @ x == x @ t).all()), bool((t @ x == xi @ t).all()),
              bool(np.allclose(d, np.round(d)))] += 1
    return round(np.linalg.det(b)), len(auts), dict(found)


def main():
    for i, rec in enumerate(json.loads(es.DATA.read_text())):
        m = es.model(rec)
        print("orbit", i, "shift classes and orders:", *torsion(m), flush=True)
        print("   right lattice:", *right(m), flush=True)


if __name__ == "__main__":
    main()
