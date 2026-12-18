"""Resolve all right momenta before the mixed deformation. Same pins as R2315."""
from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path

import sympy as sp
from export_tri_cycle_parent import labels, write_rows
from export_tri_cycle_right import SIMPLE, compare, refine
from opus_a29_full_cartan import fermions, toral_data, toral_orb

from strings4d import front_a3 as engine
from strings4d import front_a29 as model


def export(folder):
    old = model.inner_model()
    base, _ = toral_orb(old, (old.gram_l, old.gram_r), toral_data(old))
    coords = old.glued.coords
    write_rows(folder / "tri_cycle_coords.json", [labels(row) for row in coords.tolist()])
    gram = old.gram_l - old.gram_r
    right = coords[:, 26:] * SIMPLE
    d4 = refine(base, right)
    second = coords[:, 24:26] * sp.Matrix([[1, -1, 0], [0, 1, -1]])
    dual = -second.T * gram.inv()
    projector = second * dual
    action = d4.A*(sp.eye(28)-projector) + projector
    delta = sp.Matrix([[1, 0, -1]])/3
    shift = sp.Matrix([d4.h]) + delta*dual
    assert shift*action == shift and shift*second == delta
    assert all(x.is_Integer for x in action) and action**3 == sp.eye(28)
    assert all(x.is_Integer for x in 6*shift)
    z = engine.Orbifold(6, old.gram_l, old.gram_r, action, base.h, base.phiL, [], base.v)
    assert not z._z
    z.h = [Fraction(x) for x in shift]
    assert not any(v for line in model.lift_characters(z).values() for v in line)
    defect = z.closure_defect()
    assert defect < 1e-10
    projection = base.I.basis * gram * z.I.basis.T * z.I.Ginv
    assert projection * z.I.basis == base.I.basis
    worst = compare(base, z, projection)
    print("enhanced closure", defect, "massless trace error", worst, flush=True)
    records = []
    resolve = z.I.Ginv * z.I.basis * right.row_join(second)
    for k, q, h, p, n in fermions(engine.spectrum(z)):
        assert 6*p == int(6*p)
        records.append([k, labels(projection*sp.Matrix(q)), labels(h), int(6*p), int(n),
                        labels(sp.Matrix([q])*resolve)])
    write_rows(folder / "tri_cycle_enhanced.json", sorted(records))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    target = parser.parse_args().folder
    target.mkdir(parents=True, exist_ok=True)
    export(target)
