"""Exact checks of the charges of the frozen models A and B (integers and fractions, seconds).

Q_em + s t/3 = q.F with F = Y + (weak coweight) + s (colour part), s = +-1 the orientation of colour
(one sign for all the states). If F is in I and F.h_theta, F.delta are integers the electric charges
are standard at every mass in every sector (argument of R6052): I is fixed by theta and by sigma, so
p.F is an integer for all the momenta, and oscillators carry none of these charges.

Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python .../verify_frozen_charges.py
"""

import json
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import numpy as np
import sympy as sp

DATA = Path(__file__).resolve().parents[1] / "data" / "e6_frozen_moduli.json"
# h_theta of orbit 5 in the basis of I (orb.I.coords(orb.h))
H = [Fr(x) for x in "5/6 -5/6 7/6 2/3 -83/6 -25/3 2/3 -13/2 44/3 -22/3 -65/6 67/6 -1/3 0".split()]


def table(m, name):
    """(6 x charges as integers, numbers)."""
    rows = [([Fr(y) * 6 for y in x.split()], n) for x, n in m[name]]
    assert all(y.denominator == 1 for x, _ in rows for y in x)
    return np.array([[int(y) for y in x] for x, _ in rows]), np.array([n for _, n in rows])


def check(m, gi):
    """Everything is exact; gi = 6 x (inverse Gram matrix of I)."""
    out = {}
    g = np.array((6 * sp.Matrix(gi.tolist()).inv()).tolist(), dtype=int)
    q, n = table(m, "weyl")
    y6 = np.array(m["6Y"])
    roots = np.array([*m["colour"], m["weak"]])
    norm = np.einsum("ri,ij,rj->r", roots, gi, roots)                      # 6 x length^2

    def labels(x):
        z = 2 * x @ gi @ roots.T
        assert not (z % (6 * norm)).any()
        return z // (6 * norm), x @ y6 // 6                               # Dynkin labels, 6 Y
    out["k_Y"] = sp.Rational(int(2 * y6 @ g @ y6), 36)
    out["k_Y/k_2"] = out["k_Y"] * sp.Rational(int(norm[2]), 12)            # k = 2/length^2
    out["fractional charges"] = {}
    for s in (1, -1):
        for name in ("weyl", "scalars", "vectors"):
            x, k = table(m, name)
            (l1, l2, lw), y = labels(x)[0].T, labels(x)[1]
            out["fractional charges"][s, name] = int(k[(y + 3 * lw + 2 * s * (l1 - l2)) % 6 != 0]
                                                     .sum())
        a, b, w = (sp.Matrix([list(r)]) * sp.Matrix(gi.tolist()) / 6 for r in roots)
        size = [sp.Rational(int(z), 6) for z in norm]
        f = sp.Matrix([list(y6)]) / 6 + w / size[2] + sp.Rational(2 * s, 3) * (a - b) / size[0]
        gs = sp.Matrix(g.tolist())
        d = sp.Matrix([[sp.Rational(int(c), 2) for c in m["d"]]])
        h = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in H]])
        out["F", s] = {"F": list(f), "F^2": (f * gs * f.T)[0], "F.h": (f * gs * h.T)[0],
                       "F.delta": (f * gs * d.T)[0]}
    # Green-Schwarz: Tr q_i q_j q_k = (Tr q_i G_jk + 2 permutations)/12
    tr = n @ q
    cube = np.einsum("n,ni,nj,nk->ijk", n, q, q, q)
    one = np.einsum("i,jk->ijk", tr, g)
    out["Green-Schwarz violation"] = int(abs(12 * cube - 36 * (
        one + one.transpose(1, 0, 2) + one.transpose(1, 2, 0))).max())
    out["Tr q"], out["Tr Y, Y^3"] = (tr // 6).tolist(), (int(tr @ y6), int(n @ (q @ y6) ** 3))
    # global SU(2) anomaly for every root of the gauge group
    v, _ = table(m, "vectors")
    out["roots by |6 Y|"], out["SU(2) doublets"] = Counter(), Counter()
    for r in v[abs(v).any(1)] // 6:
        size2 = int(r @ gi @ r)
        lam = Counter()
        for x, k in zip(2 * q @ gi @ r, n, strict=True):
            assert x % (6 * size2) == 0
            lam[int(x // (6 * size2))] += int(k)
        assert max(lam) <= 3
        out["SU(2) doublets"][(lam[1] - lam[3]) % 2] += 1
        out["roots by |6 Y|"][abs(int(r @ y6))] += 1
    return out


def load():
    raw = json.loads(DATA.read_text())
    gi = np.rint(6 * np.array(raw["ginv"])).astype(int)
    return raw["models"], gi


if __name__ == "__main__":
    models, inverse = load()
    for label, item in zip("AB", models, strict=True):
        print(label)
        for key, value in check(item, inverse).items():
            print("  ", key, ":", value)
