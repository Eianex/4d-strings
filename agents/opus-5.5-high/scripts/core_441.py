# ruff: noqa: E501
r"""CORE-28: the energy rule of the third step on the 441 strings of core_families_h  (R11240-R11259).

A massless state of class g^a has a left momentum p, p^2 = 2.  FLOOR of the class: -f = lowest left energy q^2/2 - 1 of ANY left momentum of that class (all glue classes, before projections).  FORCE QUANTUM: r a root of the parent string
(before dividing by g); taking r away changes the left energy by 1 - r.p, so p was made from p - r with one quantum r.p - 1.
    test A   f > 0 and some root r of the parent has r.p = 1 + f.     Parent = the string already divided by h: lattice L'.
    test B   the same with the parent E8 x E8 x E6 and the 18 classes g^a h^b.
In class 0 test A holds always (f = 1, r = p).  Hence the second number: the net states of the turned classes only.
    python core_441.py run OUT.pkl      every string, both tests
"""
import json
import pickle
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path

import numpy as np
from core_families import ROOT6, ROOT8, YY, ZERO, Net, right, vectors, whole
from core_families_h import e6_elements
from core_families_states import build

DATA = Path(__file__).resolve().parent.parent / "data"
ROWS = json.loads((DATA / "core_families_h.json").read_text())
TOL = 1e-6
fr = lambda x: str(Fraction(float(x)).limit_denominator(72))   # noqa: E731
ROOTS = np.vstack([np.kron(np.eye(3)[i], r) for i, r in ((0, ROOT8), (1, ROOT8), (2, ROOT6))])


def string(n):
    if n is None:
        return Net([YY, YY, ZERO]).net(right()[0])
    d = ROWS[n]
    X = {k[2]: k for k in e6_elements()}
    return build(tuple(d["h"][0]), tuple(d["h"][1]), X[d["h"][2][2]], d["t"])


def depth(y):
    """-(lowest energy) of the coset lattice + y, every glue class."""
    return 1 - min((float((v * v).sum(1).min()) for c in range(3) if len(v := vectors(y, c, 2, exact=False))), default=2.) / 2


def largest(p, roots):
    return np.array([(roots @ x).max() - 1 for x in p]) if len(p) else np.zeros(0)


def tests(S):
    """Net states up to sign, with class a (0..3), number, floor and largest quantum for A and for B."""
    P, n, a = S.P, S.n, S.s
    out = []
    rA = S.points(0, 0, 2)
    nb = 1 if S.U is None else 3
    fB = {(x, b): depth(x * S.V + (b * S.U if b else 0)) for x in range(4) for b in range(nb)}
    fA = {x: max(fB[x, b] for b in range(nb)) for x in range(4)}
    if S.U is not None:                                                       # L' keeps only momenta with p.U whole: recompute
        fA = {x: 1 - min((float((v * v).sum(1).min()) for c in range(3) if len(v := S.points(x, c, 2, exact=False))), default=2.) / 2 for x in range(4)}
    for x in range(4):
        # every field once: class a and the opposite charge in class -a are one field; class 3 (and 0) contain both signs
        i = np.flatnonzero(a == x)
        if not len(i):
            continue
        p, w = P[i], np.abs(n[i]) * (.5 if x in (0, 3) else 1.)
        qa = largest(p, rA)
        # class h^b of each momentum: p - a V - b U in E8 + E8 + (E6 + glue)
        b = np.zeros(len(p), int)
        for k in range(1, nb):
            z = p - x * S.v - k * S.U.ravel()
            b[whole(z[:, :16] @ ROOTS[:480, :16].T).all(1) & whole(z[:, 16:] @ ROOT6.T).all(1)] = k
        if nb > 1:
            z = p - x * S.v - b[:, None] * S.U.ravel()
            assert whole(z[:, :16] @ ROOTS[:480, :16].T).all()
        qb = largest(p, ROOTS)
        for j in range(len(p)):
            out.append((x, int(b[j]), float(w[j]), fA[x], float(qa[j]), fB[x, int(b[j])], float(qb[j]), p[j]))
    return out, fA, fB


good = lambda f, q: f > TOL and abs(f - q) < TOL   # noqa: E731


def summary(t):
    s = {"net": sum(x[2] for x in t), "A": 0, "A turned": 0, "turned": 0, "B": 0, "how A": Counter(), "how B": Counter()}
    for a, b, w, fa, qa, fb, qb, _ in t:
        s["A"] += w * good(fa, qa)
        s["B"] += w * good(fb, qb)
        s["turned"] += w * (a > 0)
        s["A turned"] += w * (a > 0 and good(fa, qa))
        s["how A"][a, fr(fa), fr(max(qa, 0))] += w
        s["how B"][a, b, fr(fb), fr(max(qb, 0))] += w
    return s


def run(out):
    R = []
    for n in [None, *range(len(ROWS))]:
        t0 = time.time()
        t, fA, fB = tests(string(n))
        s = summary(t) | {"n": n, "fA": fA, "fB": fB}
        assert n is None or abs(s["net"] - ROWS[n]["net"]) < TOL, (s["net"], ROWS[n]["net"])
        R.append(s)
        print(n, f"net {s['net']:.0f} | A {s['A']:.0f} (turned {s['A turned']:.0f} of {s['turned']:.0f}) | B {s['B']:.0f} | floors A", [fr(fA[x]) for x in range(4)], f"| {time.time() - t0:.1f} s", flush=True)
        if n in (None, 271):
            print("   A", dict(s["how A"]), "\n   B", dict(s["how B"]), flush=True)
        pickle.dump(R, open(out, "wb"))


if __name__ == "__main__":
    globals()[sys.argv[1]](*sys.argv[2:])
