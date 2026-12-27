"""Hypercharges of orbit 5, su(3)_2^4 + su(3)_1 + u(1)^4, and the one with integer charges (R6024).

`solutions` runs the search of e6_orbit_embeddings.py over every branch, so it returns every affine
space of Y with the three-family index. On each space the vector of smallest norm gives the
smallest k_Y = 2 |Y|^2. A reading is `integral` if T3 + Y + triality/3 is an integer for every
massless state, so that no colour singlet has fractional electric charge. Free directions are
fixed by the smallest norm only; larger norms inside a free family are not scanned.
Run: PYTHONPATH=src python agents/opus-5.5-high/scripts/e6_orbit5_hypercharge.py
"""

import json
from collections import Counter
from fractions import Fraction as Fr

import e6_orbit_embeddings as em
import sympy as sp

NAME = "orbit 5, first shift"
READINGS = [((0, 0, 1, 0, 0), (0, 1, 0, 0, 0)), ((0, 0, 1, 0, 0), (1, 0, 0, 0, 0)),
            ((0, 1, 0, 0, 0), (0, 0, 1, 0, 0)), ((0, 1, 0, 0, 0), (1, 0, 0, 0, 0)),
            ((1, 0, 0, 0, 0), (0, 0, 1, 0, 0)), ((1, 0, 0, 0, 0), (0, 1, 0, 0, 0)),
            ((0, 0, 1, 0, 0), (0, 0, 0, 1, 0)), ((0, 1, 0, 0, 0), (0, 0, 0, 1, 0)),
            ((1, 0, 0, 0, 0), (0, 0, 0, 1, 0))]
A2 = sp.Matrix([[1, -sp.Rational(1, 2)], [-sp.Rational(1, 2), 1]])


def load():
    t = json.loads(em.DATA.read_text())[NAME]
    return t, [(d, [Fr(x) for x in u], k) for d, u, k in t["states"]]


def reading(col, weak):
    """(charge table {(p, q, 2 spin): Counter(charges)}, orientation flipped?)."""
    t, states = load()
    cont = em.content(states, t["ranks"], col, weak)
    return cont, em.nonabelian(cont)[1, 0, 1] < 0


def solutions(cont, flip):
    found = {}
    em.exact(cont, flip, limit=10**6, every=found)
    return list(found.values())


def gram(col, weak):
    """Norm of a hypercharge vector written as a functional on the charges of `content`."""
    t, _ = load()
    out = []
    for level, c, w in zip(t["levels"], col, weak, strict=True):
        if not c:                                       # a p + b q = 2 (a r1 + b r2).weight / |r|^2
            out.append(sp.Matrix([[6 * level]]) if w else 2 * level * A2)
    return sp.diag(*out, sp.Matrix([[sp.Rational(x) for x in r] for r in t["u1_gram"]]))


def smallest(sol, g):
    """(smallest k_Y on the affine space, its hypercharge vector)."""
    a = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in r] for r, _ in sol.values()])
    b = sp.Matrix([sp.Rational(x.numerator, x.denominator) for _, x in sol.values()])
    gi = g.inv()
    y = (gi * a.T * (a * gi * a.T).inv() * b).T
    return 2 * (y * g * y.T)[0], tuple(Fr(int(x.p), int(x.q)) for x in y)


def charge(v, y):
    return sum((a * b for a, b in zip(v, y, strict=True)), Fr(0))


def integral(cont, flip, y):
    return all((charge(v, y) + Fr(s, 2) + Fr((q - p) if flip else (p - q), 3)).denominator == 1
               for (p, q, s), c in cont.items() for v in c)


def spectrum(cont, flip, y):
    """{(p, q, 2 spin): {Y: number of left-handed multiplets}} with (3,2) for the quarks."""
    out = {}
    for (p, q, s), c in cont.items():
        d = out.setdefault((q, p, s) if flip else (p, q, s), Counter())
        for v, n in c.items():
            d[str(charge(v, y))] += n
    return {k: dict(d) for k, d in out.items()}


def main():
    for col, weak in READINGS:
        cont, flip = reading(col, weak)
        ys = {smallest(s, gram(col, weak)) for s in solutions(cont, flip)}
        good = [(k, y) for k, y in ys if integral(cont, flip, y)]
        print("colour", col, "weak", weak, "hypercharges by k_Y",
              {str(k): n for k, n in sorted(Counter(k for k, _ in ys).items())},
              "integral:", len(good), flush=True)
        for k, y in good:
            print("    k_Y", k, "Y", [str(x) for x in y])
            print("   ", spectrum(cont, flip, y), flush=True)


if __name__ == "__main__":
    main()
