"""Exact checks of the hypercharge, the anomalies and the electric charges of model 610 (R6050).

All arithmetic is with fractions. Charges q are the pairings of the momentum with the basis of I,
so a charge c.q is the pairing with the vector c.(basis of I). Colour = simple factor 2, weak = 1.
Q + t/3, t the triality, is an integer on every state iff the vector F below pairs to an integer
with the whole momentum lattice of the orbifold.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts
    python .../verify_610_hypercharge.py [ORB.pkl FULL.pkl]
(without arguments: only the stored fermions; with them also the bosons and the twisted sectors)
"""

import itertools
import json
import pickle
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import e6_no_susy_orbits as eo
import numpy as np
import sympy as sp

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_no_susy_orbits.json"


def rational(x, den=720):
    y = Fr(float(x)).limit_denominator(den)
    assert abs(float(y) - float(x)) < 1e-7, x
    return y


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def main(files):
    raw = json.loads(DATA.read_text())
    gi = [[rational(x) for x in r] for r in raw["ginv"]]
    gram = [[Fr(int(x.p), int(x.q)) for x in r] for r in sp.Matrix(
        [[sp.Rational(x.numerator, x.denominator) for x in r] for r in gi]).inv().tolist()]

    def up(q):                                     # charge -> coordinates in the basis of I
        return [dot(r, q) for r in gi]

    def ip(x, y):
        return dot(x, up(y))
    m = next(x for x in raw["models"] if x["index"] == 610)
    ferm = [([Fr(y) for y in x.split()], n) for x, n in m["weyl"]]
    q = np.array([[float(y) for y in x] for x, _ in ferm])
    n = np.array([k for _, k in ferm])
    num = {"gi": np.array(raw["ginv"]), "simple": [[np.array(x, float) for x in f]
                                                      for f in raw["simple"]]}
    colour, weak = next((f, x) for c, w, f, x in eo.choices(num, m["d"]) if (c, w) == (2, 1))
    ms = eo.multiplets(q, n, num["gi"], colour, weak)
    print("solutions", eo.hypercharge(ms, [*colour, weak]))
    c = [rational(x) / 6 for x in eo.level(eo.hypercharge.last, num["gi"])[1]]
    colour, weak = [[rational(x) for x in r] for r in colour], [rational(x) for x in weak]
    print("6 c =", [str(6 * x) for x in c])

    # the unbroken roots: all of them must be neutral or in the adjoint of the hidden group
    systems = [eo.root_system([np.array(x, float) for x in f], num["gi"]) for f in raw["simple"]]
    unbroken = [[[rational(x) for x in r] for r in s if eo.even(r, np.array(m["d"]))]
                for s in systems]
    print("unbroken roots", [len(s) for s in unbroken], "lengths^2",
          [sorted({str(ip(r, r)) for r in s}) for s in unbroken])
    assert all(dot(r, c) == 0 for s in unbroken for r in s)
    print("Y orthogonal to all the unbroken roots")
    print("k_Y = 2 c G c =", 2 * dot(c, [dot(r, c) for r in gram]),
          " levels: colour", 2 / ip(colour[0], colour[0]), "weak", 2 / ip(weak, weak))

    def tr(f):
        return sum(k * f(x) for x, k in ferm)

    def y(x):
        return dot(c, x)

    def lab(x, r):
        return 2 * ip(x, r) / ip(r, r)
    print("Tr Y", tr(y), "Tr Y^3", tr(lambda x: y(x) ** 3),
          "Tr Y H^2 per factor", [str(tr(lambda x, s=s: y(x) * lab(x, s[0]) ** 2)) for s in unbroken
                                    if s])
    # mixed anomalies with every direction of the Cartan
    unit = [[Fr(i == j) for j in range(14)] for i in range(14)]
    print("Tr Y^2 q_i", {str(tr(lambda x, u=u: y(x) ** 2 * dot(u, x))) for u in unit})
    mixed = [[tr(lambda x, i=i, j=j: y(x) * x[i] * x[j]) for j in range(14)] for i in range(14)]
    print("Tr Y q_i q_j all zero:", not any(any(r) for r in mixed))
    lin = [tr(lambda x, i=i: x[i]) for i in range(14)]

    def cubic(i, j, k):
        return tr(lambda x: x[i] * x[j] * x[k])
    ok = all(cubic(i, j, k) * 12 == lin[i] * gram[j][k] + lin[j] * gram[i][k]
             + lin[k] * gram[i][j]
             for i, j, k in itertools.combinations_with_replacement(range(14), 3))
    print("Green-Schwarz identity, exact:", ok, " Tr q =", [str(x) for x in lin])

    # global SU(2) anomaly: number of doublets of each su(2) (weights +1 minus weights +3, even)
    for i, s in enumerate(unbroken):
        for r in s if len(s) == 2 else s[:1]:
            w = Counter()
            for x, k in ferm:
                w[lab(x, r)] += k
            index = sum(k * (w[j] - w[j + 2]) * d for j, k, d in ((1, 1, 1), (3, 1, 10)))
            print("factor", i, "weights", {str(a): b for a, b in sorted(w.items())},
                  "2 T index mod 2:", index % 2)
    # pure SU(3) cubic anomalies
    for i, s in enumerate(unbroken):
        if len(s) == 6:
            a = next(b for b in s)
            b = next(x for x in s if ip(x, a) == -ip(a, a) / 2)
            e8 = [u + 2 * v for u, v in zip(a, b, strict=True)]
            print("factor", i, "Tr T8^3 =", tr(lambda x, e8=e8: ip(x, e8) ** 3))

    # electric charge plus triality as one vector F of I x Q
    a, b = colour
    tri = [(u + 2 * v) / 3 / (ip(a, a) / 2) for u, v in zip(up(a), up(b), strict=True)]
    t3 = [v / ip(weak, weak) for v in up(weak)]
    fractions = {}
    for s1, s2 in itertools.product((1, -1), repeat=2):
        f = [s1 * u + v + s2 * w for u, v, w in zip(tri, t3, c, strict=True)]
        bad = sum(k for x, k in ferm if dot(f, x).denominator != 1)
        fractions[s1, s2] = f, bad
    key, (f, bad) = min(fractions.items(), key=lambda t: t[1][1])
    print("F = +-t/3 + T3 + Y, signs", key, "fermions with fractional charge", bad)
    print("F in the basis of I:", [str(x) for x in f], " F^2 =",
          dot(f, [dot(r, f) for r in gram]))
    if files:
        orb = pickle.loads(Path(files[0]).read_bytes())["orb"]
        states = pickle.loads(Path(files[1]).read_bytes())[5, 610, 1][1]
        h = [Fr(x) for x in orb.I.coords(orb.h)]
        d = [Fr(int(x), 2) for x in m["d"]]
        print("F.h =", dot(f, [dot(r, h) for r in gram]),
              " F.delta =", dot(f, [dot(r, d) for r in gram]))
        out = Counter()
        for k, st in states.items():
            for (x, _, r), mult in st.items():
                out[k, "boson" if r[0].denominator == 1 else "fermion", str(dot(f, x) % 1)] += mult
        print("Q + t/3 mod 1 over all the massless states:")
        for k, v in sorted(out.items(), key=str):
            print("  ", k, v)


if __name__ == "__main__":
    main(sys.argv[1:])
