"""Refine the mixed point by resolving its right D4 currents.

Same public inputs and environment as export_tri_cycle_deformations.py.
The external generator supplies the unmodified modular transformations.
"""
import json
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path

import sympy as sp
from export_tri_cycle_deformations import EXTRA, Y_DIRECTION, move
from export_tri_cycle_parent import labels, write_rows
from opus_a29_full_cartan import fermions, toral_data, toral_orb

from strings4d import front_a3 as engine
from strings4d import front_a29 as model

SIMPLE = sp.Matrix([[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]])
SHIFT = sp.Matrix([[0, 1, 2, 3]]) / 6


def refine(orb, right):
    """Replace the two right rotations by their conjugate torus element."""
    gram = orb.gram_l - orb.gram_r
    dual = -right.T * gram.inv()
    assert dual * right == sp.eye(4)
    assert dual * orb.gram_l == sp.zeros(4, 28)
    projector = right * dual
    action = orb.A * (sp.eye(28) - projector) + projector
    assert action**3 == sp.eye(28) and all(x.is_Integer for x in action)
    shift = sp.Matrix([orb.h]) + SHIFT * dual
    assert shift * action == shift and shift * right == SHIFT
    assert all(x.is_Integer for x in 6*shift)
    # The constructor requires an initial purely left shift. The shift is
    # read at untwisted trace generation, before the first modular transform.
    z = engine.Orbifold(6, orb.gram_l, orb.gram_r, action, orb.h,
                        orb.phiL, [Fraction(1, 3)], orb.v)
    assert not z._z
    z.h = [Fraction(x) for x in shift]
    assert not any(v for line in model.lift_characters(z).values() for v in line)
    return z


def compare(orb, z, projection):
    """Check all thirty-six traces, including the projected-out states."""
    worst = 0.0
    for a, b in product(range(6), repeat=2):
        resid = defaultdict(complex, orb.expand(a, b))
        for (q, p, h), n in z.expand(a, b).items():
            resid[tuple(map(Fraction, projection * sp.Matrix(q))), p, h] -= n
        worst = max(worst, max(map(abs, resid.values()), default=0.0))
    assert worst < 1e-8, worst
    return worst


def scaled(matrix):
    den = int(sp.ilcm(*[sp.Rational(x).q for x in matrix]))
    return [den, [[int(x) for x in row] for row in (matrix*den).tolist()]]


def export(folder):
    old = model.inner_model()
    base, _ = toral_orb(old, (old.gram_l, old.gram_r), toral_data(old))
    orb = move(old, base, Y_DIRECTION + 2*EXTRA)
    right = old.glued.coords[:, 26:] * SIMPLE
    gram = orb.gram_l - orb.gram_r
    z = refine(orb, right)
    defect = z.closure_defect()
    assert defect < 1e-10
    projection = orb.I.basis * gram * z.I.basis.T * z.I.Ginv
    assert projection * z.I.basis == orb.I.basis
    worst = compare(orb, z, projection)
    spec = engine.spectrum(z)
    assert engine.supersymmetries(z, spec) == 1 and engine.tachyons(z) == 0
    print("D4 closure", defect, "massless trace error", worst, flush=True)
    records = []
    for k, q, h, p, n in fermions(spec):
        charges = labels(projection * sp.Matrix(q))
        momenta = labels(sp.Matrix([q]) * z.I.Ginv * z.I.basis * right)
        records.append([k, charges, labels(h), int(6*p), int(n), momenta])
    assert len(records) == 83 and all(6*p == int(6*p) for _, _, _, p, _ in fermions(spec))
    write_rows(folder / "tri_cycle_right.json", sorted(records))
    geometry = {"gram": gram, "action": orb.A, "fixed": orb.I.basis,
                "shift": sp.Matrix([orb.h]), "right": right}
    data = [json.dumps(name) + ": " + json.dumps(scaled(m)) for name, m in geometry.items()]
    (folder / "tri_cycle_lattice.json").write_text("{\n  " + ",\n  ".join(data) + "\n}\n")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    target = parser.parse_args().folder
    target.mkdir(parents=True, exist_ok=True)
    export(target)
