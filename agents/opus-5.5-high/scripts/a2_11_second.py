# ruff: noqa: E501
"""Second presentation of the order-18 model with all roots kept (task a2-11-build).

g^6 of that model is a purely left shift of order 3; dividing by it first gives the lattice
E6^3 A2^2 (glue word 11100), where g has order 6: the last two E6 are exchanged with a sign, so are
the two A2, and a shift breaks each E6 to SU(3)^3.  The right twist is unchanged.  Its spectrum shows
all 14 Cartan charges, so it gives the representations under the full gauge group.

  python FILE shifts           shifts tried and their level matching
  python FILE run RIGHT NUMBER engine run, stored in /tmp/a2-11-build/second_RIGHT_NUMBER.pkl
"""

import itertools
import pickle
import sys
import time
from fractions import Fraction as Fr

import a2_11_build as ab
import a2cubed_lattices as al
import numpy as np
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_a29 as f29

KINDS = "66622"
OFF = [0, 6, 12, 18, 20, 22]
LEFT = (Fr(1, 2),) * 4


def frac(m, den=18):
    r = np.round(np.array(m, float) * den)
    assert np.abs(r - np.array(m, float) * den).max() < 1e-9
    return sp.Matrix(r.astype(int).tolist()) / den


def gens():
    """Class-1 vectors of each block (simple-root coordinates)."""
    return {k: frac([al.GEN[k]]) for k in "62"}


def put(vals):
    """28-component vector from {block: row}; blocks 5, 6, 7 are the right planes."""
    v = sp.zeros(1, 28)
    for b, x in vals.items():
        o = OFF[b] if b < 5 else 22 + 2 * (b - 5)
        v[0, o : o + x.cols] = x
    return v


def base(right):
    w = gens()
    e6, a2 = w["6"], w["2"]
    rows = [sp.eye(28).row(i) for i in range(28)]
    rows.append(put({0: e6, 1: e6, 2: e6}))
    # right plane 1 <-> (0, 1, -1, 0, 0): turned to its opposite; planes 2, 3 <-> the two A2
    rows += [put({1: e6, 2: -e6, 5: a2}), put({3: a2, 6: a2}), put({4: a2, 7: a2})]
    basis = sp.Matrix(al.lattice_basis(np.array((sp.Matrix.vstack(*rows) * 3).tolist()).astype(object)).tolist()) / 3
    cart = {k: sp.Matrix(np.array(al.cartan(k)).astype(int).tolist()) for k in "62"}
    gl = sp.diag(*[cart[k] for k in KINDS], sp.zeros(6, 6))
    gr = sp.diag(sp.zeros(22, 22), *([ab.A2] * 3))
    amb = sp.zeros(28, 28)
    amb[0:6, 0:6] = sp.eye(6)
    amb[6:12, 12:18] = amb[12:18, 6:12] = sp.eye(6)
    amb[18:20, 20:22] = amb[20:22, 18:20] = -sp.eye(2)
    blocks = ab.RIGHTS[right][0]
    amb[22:24, 22:24] = blocks[0]
    amb[24:26, 26:28] = amb[26:28, 24:26] = ab.R60
    gram = basis * (gl - gr) * basis.T
    assert all(x.is_integer for x in gram) and abs(gram.det()) == 1
    action = basis * amb * basis.inv()
    assert all(x.is_integer for x in action), "g does not keep the lattice"
    _, ang, v = ab.RIGHTS[right]
    orb = fa.Orbifold(6, basis * gl * basis.T, basis * gr * basis.T, action, [Fr(0)] * 28, LEFT, ang, v)
    orb.ambient, orb.gl = basis, gl
    print("lift:", f29.lift_obstruction(orb)[0], {d: any(x) for d, x in f29.lift_characters(orb).items()})
    return orb


def shifts(orb):
    """h = (w4 / 3 + c w, (w4 / 3 + c' w) / m on the exchanged E6, z on the A2 pair), as ambient rows."""
    e6, a2 = gens()["6"], gens()["2"]
    w4 = frac([np.linalg.inv(al.cartan("6"))[3]])  # the node with mark 3
    out = []
    for s1, s2, c1, c2, c3 in itertools.product((1, 2), (1, 2), range(3), range(3), range(3)):
        h = put({0: s1 * w4 / 3 + c1 * e6, 1: s2 * w4 / 3 + c2 * e6 / 2, 2: s2 * w4 / 3 + c2 * e6 / 2,
                 3: c3 * a2 / 2, 4: -c3 * a2 / 2})
        n2 = (h * orb.gl * h.T)[0]
        six = 6 * h * (orb.gl) * orb.ambient[:, :].T
        ok = all(x.is_integer for x in six)
        out.append(((s1, s2, c1, c2, c3), n2, ok and (3 * n2).is_integer, h))
    return out


def run(right, number):
    t0 = time.time()
    orb = base(right)
    name, n2, ok, h = [s for s in shifts(orb) if s[2]][number]
    x = list(h * orb.ambient.inv())
    m = fa.Orbifold(6, orb.gram_l, orb.gram_r, orb.A, [Fr(int(y.p), int(y.q)) for y in x], orb.phiL, orb.phiR, orb.v)
    chars = f29.lift_characters(m)
    m.lift_z = {d: [Fr(v, 2) for v in vals] for d, vals in chars.items() if any(vals)}
    print(right, number, name, "h^2", n2, {d: (lt.r, lt.det) for d, lt in m.lats.items()}, flush=True)
    res = {"right": right, "N": 6, "v": name, "I": m.I.basis * orb.ambient, "gl": orb.gl, "spec": {}, "below": {}, "closure": None}
    for a in range(6):
        res["spec"][a] = m.sector(a)
        print("sector", a, sum(res["spec"][a].values()), f"[{time.time() - t0:.0f} s]", flush=True)
    res["closure"] = m.closure_defect([(a, b) for a in range(4) for b in range(6)])
    print("closure", res["closure"], f"[{time.time() - t0:.0f} s]", flush=True)
    (ab.TMP / f"second_{right}_{number}.pkl").write_bytes(pickle.dumps(res))


if __name__ == "__main__":
    if sys.argv[1] == "shifts":
        for i, s in enumerate(x for x in shifts(base("Z6I-swap")) if x[2]):
            print(i, s[:3])
    else:
        run(sys.argv[2], int(sys.argv[3]))
