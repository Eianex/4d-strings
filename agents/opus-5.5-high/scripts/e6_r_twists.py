"""Orbit 0: twists of the right planes 1, 2 that allow a translation along plane 3 (R6046).

Follows e6_scherk_schwarz.py. g' = x d must be an automorphism of the Narain lattice Gamma, with d
a translation of the plane-3 torus. If the torus is large and d is a translation, x acts trivially
on the whole (2, 2) block B of the torus (left partner included). Let R be the lattice of right
planes 1 and 2. Gamma contains vectors r + b, r in R* and b in B* (`glue`), so x r - r must lie in
R. The condition does not depend on the moduli or on the action on the gauge lattice.
`allowed` lists the isometries of R that commute with t^2 and pass: (order, commutes with t,
x = 1 or t^2 or t^4, x^2 in {t^2, t^4}): number. Those that fail include -1 and all the elements
that t inverts. Up to t^2 one coset is left whose square is susy-preserving as a rotation:
x = (1, -1) on the two planes. Its square is a 2 pi rotation, (-1)^F, so g'^2 is the g' of R6045
(this file said that the t sectors give no net family; that used R6045, refuted: the families of
this coset are not computed). `phases` shows that t x has no invariant spinor, so the
other fixed points break supersymmetry locally.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_r_twists.py [--cache FILE]
"""

import sys
from collections import Counter

import e6_thresholds as et
import numpy as np
import sympy as sp
from e6_scherk_schwarz import isometries


def glue(d):
    """(Gram of -R, matrix of t on R, classes r of the vectors r + b, index in R* / R)"""
    geo, form, c = et.geometry(d), d["form"], d["coords"]
    p, q = geo["pair"]

    def proj(b):
        return form * b.T * (b * form * b.T).inv() * b

    def lattice(pr):
        return et.null(c * (sp.eye(30) - pr) * form) * c        # vectors of Gamma fixed by pr
    pr = proj(sp.Matrix.vstack(geo["right"][1], geo["right"][2]))
    pb = proj(sp.Matrix.vstack(p - q, geo["right"][3]))
    r, b, both = (lattice(x) for x in (pr, pb, pr + pb))
    g = r * form * r.T
    t = r * geo["act"] * form * r.T * g.inv()
    cls = both * form * r.T * g.inv()
    det = [(x * form * x.T).det() for x in (r, b, both)]
    return (np.array((-g).tolist(), int), np.array(t.tolist(), int),
            np.array(cls.tolist(), float), sp.sqrt(det[0] * det[1] / det[2]))


def allowed(gram, t, cls):
    one, t2 = np.eye(4, dtype=int), t @ t
    good, bad = Counter(), Counter()
    for x in isometries(gram):
        if (x @ t2 != t2 @ x).any():
            continue
        y, n = x, 1
        while (y != one).any():
            y, n = y @ x, n + 1
        move = cls @ x - cls
        even = [one, t2, t2 @ t2]
        key = (n, bool((x @ t == t @ x).all()), any((x == e).all() for e in even),
               any((x @ x == e).all() for e in even[1:]))
        (good if np.allclose(move, np.round(move)) else bad)[key] += 1
    return dict(good), dict(bad)


def phases(m):
    """Spin phases (in turns, mod 1) of an order-6 rotation m of R together with -1 on plane 3."""
    w = np.angle(np.linalg.eigvals(m)) / (2 * np.pi)
    a, b = sorted(x for x in w if x > 1e-9)[:2] if (w > 1e-9).sum() == 2 else (0., 0.)
    return sorted({round(abs((s * a + u * b + .5) / 2 + k / 2) % 1, 4)
                   for s in (1, -1) for u in (1, -1) for k in (0, 1)})


def main(args):
    d = et.setup(args[args.index("--cache") + 1] if "--cache" in args else None)
    gram, t, cls, index = glue(d)
    print("det R", round(np.linalg.det(gram)), "glue between R and B of order", index)
    good, bad = allowed(gram, t, cls)
    print("allowed:", good)
    print("excluded:", bad)
    flip = -t @ t                                           # t x, x = -t up to t^2
    print("spin phases of t:", phases(t), "of t x:", phases(flip))


if __name__ == "__main__":
    main(sys.argv[1:])
