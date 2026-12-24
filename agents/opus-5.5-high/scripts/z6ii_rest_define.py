"""Self-contained definitions of the three-family contents of z6ii_rest_models.json (task z6ii-rest).

Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE MODELS.json OUT.json"""

import json
import sys

import e6_z6i_scan as sc
import numpy as np
import sympy as sp
import z6ii_rest_engine as ze

TOP = [3, 5, 6, 7, 8, 9, 11, 12]
README = """Gamma = Z-span of the 28 rows of `basis` (ambient coordinates: 24 left = simple-root
coordinates of E6^4, blocks 0-3, then 6 right). Inner product: basis . form . basis^T = gram, even
unimodular, signature (22, 6). The ambient space has 24 + 6 dimensions; the rows span the 28 that
are orthogonal to a fixed left A2 plane (block 2 in case A, block 3 in case B). Vectors are rows; the point group acts on the right:
p -> p . matrix, matrices given in Gamma coordinates.
x   (order 2): matrix `x` (exchange of blocks 0 and 1, diagram flip of block 3, purely left, eight
    eigenvalues -1), shift `shift x` (left), nothing on the right movers or their fermions.
eta (order 6): matrix `eta` (purely right, eigen-angles 1/6, 1/3, -1/2, same twist on the right
    fermions, first entry 0 for the spacetime plane), shift `shift eta` (left).
Phase of exp(i p.X), p fixed: exp(2 pi i p.shift), no further sign. In the sector
x^a eta^b (d = shift x, h = shift eta), on the lowest left state of momentum p: eta gives
exp 2 pi i (p.h - (a d + b h).h / 2 + a t); for a = 0 and p fixed by x, x gives
exp 2 pi i (p.d - b d.h / 2 - b t). Here t = d.h / 2 + k / 2; k = `torsion k` is the choice (the other value is another model).
Standard Model weights of a state with left ambient momentum p (24 numbers, projected on the part
fixed by x): row . p for the four rows of `charges`: colour Dynkin labels (t1, t2), weak label t3
(twice the isospin) and 6Y. Q = (0, 1, 1, 1), u^c = (1, 0, 0, -4), d^c = (1, 0, 0, 2) as highest
weights, L = (0, 0, 1, -3), e^c = (0, 0, 0, 6), or all conjugate. Levels 2, 2, k_Y = 10/3."""


def st(m):
    return [[str(x) for x in row] for row in sp.Matrix(m).tolist()]


def define(i, one):
    row = one["row"]
    d, h = (np.array(row[k]) / 216 for k in ("216 d", "216 h"))
    dl = None if row["216 delta"] is None else np.array(row["216 delta"]) / 216
    m = ze.Model(row["case"], d, h, dl)
    a, b, w, f = (np.array(x) for x in row["frame"])
    q = sc.euclid(sc.proj(np.eye(24)))
    la, lb, lw = 2 * q @ a, 2 * q @ b, 2 * q @ w
    cov = np.array([la, lb, lw, 6 * q @ f - 4 * la - 2 * lb - 3 * lw])
    exact = np.round(cov * 12)
    assert np.abs(cov * 12 - exact).max() < 1e-4, np.abs(cov * 12 - exact).max()
    g = m.coords * m.form * m.coords.T
    assert abs(g.det()) == 1 and m.x * g * m.x.T == g and m.eta * g * m.eta.T == g
    dv, hv = sp.Matrix([m.d]), sp.Matrix([m.h])
    assert dv * m.x == dv and hv * m.eta == hv
    assert hv * m.x == hv and dv * m.eta == dv
    return {"content": i, "case": row["case"], "group": one["group"], "pairs": one["pairs"],
            "basis": st(m.coords), "gram": st(g), "x": st(m.x), "eta": st(m.eta),
            "shift x": [str(t) for t in m.d], "shift eta": [str(t) for t in m.h],
            "shift x, ambient": [str(sp.Rational(t, 216)) for t in row["216 d"]],
            "shift eta, ambient": [str(sp.Rational(t, 216)) for t in row["216 h"]],
            "torsion k": row["k"], "right twist": ["0", "1/6", "1/3", "-1/2"],
            "charges": st(sp.Matrix(4, 24, lambda r, c: sp.Rational(int(exact[r, c]), 12)))}, m.form


def main(models, out):
    data = json.load(open(models, encoding="utf8"))
    got = [define(i, data[i]) for i in TOP]
    res = {"read me": README, "form": st(got[0][1]), "models": [x[0] for x in got]}
    with open(out, "w", encoding="utf8", newline="\n") as fo:
        json.dump(res, fo, ensure_ascii=False)
        fo.write("\n")


if __name__ == "__main__":
    main(*sys.argv[1:])
