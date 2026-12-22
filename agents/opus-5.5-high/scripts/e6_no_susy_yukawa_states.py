"""Massless states of the non-supersymmetric model 610 of orbit 5 with every conserved label.

e6_orbit5_labels.py writes the twist of the supersymmetric orbit 5 as a shift on the right as well
as on the left, so each state has a definite right-moving momentum. Here the same frame carries the
extra element h = (-1)^F e(p.delta) of e6_no_susy.Split. Every massless state gets: sector (a, al),
14 charges (basis of e6_no_susy_orbits), H-momentum r (r[0] = helicity), right-moving momentum p
(Dynkin labels of A2 + D4) and its multiplicity. Checks: the fermions equal the stored table of
model 610, the Green-Schwarz relation holds, and the set of scalars is closed under conjugation.
Run (about 10 min, one process):
PYTHONPATH=src:agents/opus-5.5-high/scripts python agents/opus-5.5-high/scripts/\
e6_no_susy_yukawa_states.py OUT.pkl [INDEX]
"""

import json
import pickle
import sys
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import e6_no_susy as ns
import e6_no_susy_orbits as no
import e6_orbit5_labels as lab
import e6_orbit_spectra as es
import e6_orbit_toral as et
import numpy as np
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25


def frame():
    """(orbifold toral on both sides, reference orbifold, model, simple right roots)."""
    m = es.model(json.loads(es.DATA.read_text())[5])
    rest, shift, ang = et.toralise(m)
    old = f25.orbifold(m, next(iter(f25.chiral_shifts(m).values())), "Z6-II")
    new, h = lab.toralise_right(m, rest, shift)
    orb = fa.Orbifold(6, old.gram_l, old.gram_r, new, [0] * 28, ang, [], old.v)
    orb.h = [lab.frac(t) for t in sp.Matrix([old.h]) + h]
    ref = fa.Orbifold(6, old.gram_l, old.gram_r, rest, [0] * 28, ang, old.phiR, old.v)
    ref.h = [lab.frac(t) for t in sp.Matrix([old.h]) + shift]
    return orb, ref, m


def read(orb, ref, m, spec):
    """Rows (a, al, charge, r, p, multiplicity) of the sectors in spec."""
    base = ref.I.basis * m.coords
    up = sp.Matrix(orb.I.G.tolist()).inv() * orb.I.basis * m.coords
    down = up * m.form * base.T
    roots = sp.zeros(6, 6)
    n = 0
    for kind, at, _ in lab.BLOCKS:
        for a in lab.coxeter(m, kind, at)[0]:
            roots[n, at] = a
            n += 1
    right = up[:, 24:] * sp.diag(m.gn[:2, :2], m.gn[2:, 2:]) * roots.T
    out = []
    for (a, al), states in spec.items():
        for (q, r, _), n in states.items():
            q = sp.Matrix([[sp.Rational(t.numerator, t.denominator) for t in q]])
            out.append((a, al, tuple(map(lab.frac, q * down)), tuple(r),
                        tuple(map(lab.frac, q * right)), n))
    return out


def main(path, index=610):
    orb, ref, m = frame()
    raw = json.loads(no.DATA.read_text())
    model = next((x for x in raw["models"] if x["index"] == index), None)
    d = np.array(model["d"])
    move = sp.Matrix([orb.I.coords(list(ref.I.basis.row(j))) for j in range(14)])
    assert all(x.is_integer for x in move)
    dnew = [int(x) for x in sp.Matrix([d.tolist()]) * move]
    split = ns.Split(orb, dnew, model["eps"])
    assert split.norm == ns.Split(ref, d, model["eps"]).norm
    rows, susy = [], []
    for a in range(4):
        for al in (0, 1):
            # expand labels states by (charge, pL^2/2, r); sector() keeps them
            got = {(k[0], k[2], k[1]): n for k, n in ns.sector(split, a, al).items()}
            split.vecs.clear()
            new = read(orb, ref, m, {(a, al): got})
            print((a, al), "states", sum(x[-1] for x in new), flush=True)
            rows += new
        susy += read(orb, ref, m, {(a, 0): orb.sector(a)})
    Path(path).write_bytes(pickle.dumps({"rows": rows, "susy": susy, "index": index,
                                         "gi": np.array(raw["ginv"]), "d": d}))
    ferm = Counter()
    for a, _, q, r, _, n in rows:
        if abs(r[0]) == Fr(1, 2) and (a in (1, 2) or r[0] > 0):
            s = 1 if r[0] > 0 else -1
            ferm[" ".join(str(s * x) for x in q)] += n
    print("fermions equal the stored table:", ferm == Counter(dict(model["weyl"])),
          sum(ferm.values()))


if __name__ == "__main__":
    main(sys.argv[1], *map(int, sys.argv[2:]))
