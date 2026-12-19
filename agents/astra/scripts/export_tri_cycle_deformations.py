"""Generate R2308-09 with the two public inputs specified in tri-cycle-mixing.md.

Use the same environment and output directory as export_tri_cycle_parent.py.
No files outside the selected output directory are created by this script.
"""
from argparse import ArgumentParser
from pathlib import Path

import sympy as sp
from export_tri_cycle_parent import labels, write_rows
from opus_a29_full_cartan import check_anomalies, fermions, toral_data, toral_orb

from strings4d import front_a3 as engine
from strings4d import front_a29 as model

PARAMETER = sp.Rational(1, 100)
Y_DIRECTION = sp.Matrix([[0, 0, 0, 0, 0, 5, -1, 1, -1, -1]])
EXTRA = sp.Matrix([[0, 0, 0, 0, 2, 2, 1, 1, -1, -1]])


def move(old, orb, direction, t=PARAMETER):
    """Mix the signed orbit of a Cartan current with the order-three right plane."""
    ambient = old.glued
    g, gram = orb.A, orb.gram_l - orb.gram_r
    diagonal = direction * orb.I.basis
    u = (diagonal * ambient.coords)[:, :6]
    first = sp.Matrix([model.to_gamma_m(ambient, u.row_join(sp.zeros(1, 18)))])
    second, third = first * g, first * g**2
    assert third * g == first and first + second + third == diagonal
    left = (first - second).col_join(second - third)
    right_action = ambient.theta
    r = (right_action**2 + right_action + sp.eye(6)).T.nullspace()[0].T
    pair = sp.zeros(2, 24).row_join(r.col_join(r * right_action))
    right = pair * ambient.form * ambient.coords.T * gram.inv()
    order_three = sp.Matrix([[0, 1], [-1, -1]])
    assert left * g == order_three * left and right * g == order_three * right
    norm = (first * gram * first.T)[0]
    assert -right * gram * right.T == sp.Matrix([[2, -1], [-1, 2]])
    assert left * gram * left.T == -norm * right * gram * right.T
    assert left * gram * right.T == sp.zeros(2)
    a, b = (1 + norm*t*t)/(1 - norm*t*t), 2*t/(1 - norm*t*t)
    assert a**2 - norm*b**2 == 1
    planes = left.col_join(right)
    mixing = sp.BlockMatrix([[a*sp.eye(2), norm*b*sp.eye(2)],
                             [b*sp.eye(2), a*sp.eye(2)]]).as_explicit()
    dual = gram * planes.T * (planes * gram * planes.T).inv()
    boost = sp.eye(28) + dual * (mixing - sp.eye(4)) * planes
    assert boost * gram * boost.T == gram and boost * g == g * boost
    assert sp.Matrix([orb.h]) * boost == sp.Matrix([orb.h])
    for j in (1, 2):
        assert orb.lats[j].basis * boost == orb.lats[j].basis
    moved = engine.Orbifold(6, boost * orb.gram_l * boost.T, boost * orb.gram_r * boost.T,
                            g, orb.h, orb.phiL, orb.phiR, orb.v)
    assert moved.I.basis == orb.I.basis
    assert not any(z for v in model.lift_characters(moved).values() for z in v)
    print("first block", u, "norm", norm, "parameters", a, b, flush=True)
    return moved


def export(moved, folder, name, totals, nvec):
    defect = moved.closure_defect()
    assert defect < 1e-10
    spec = engine.spectrum(moved)
    assert [sum(spec[i].values()) for i in range(6)] == totals
    assert engine.supersymmetries(moved, spec) == 1 and engine.tachyons(moved) == 0
    check_anomalies(spec, sp.Matrix(moved.I.G.tolist()))
    vectors = engine.gauge_bosons(spec)
    assert vectors.keys() == {0} and sum(vectors[0].values()) == nvec
    roots = sorted([labels(q), int(n)] for (q, _), n in vectors[0].items())
    assert all(6*p == int(6*p) for _, _, _, p, _ in fermions(spec))
    rows = [[k, labels(q), labels(h), int(6*p), int(n)] for k, q, h, p, n in fermions(spec)]
    write_rows(folder / f"tri_cycle_{name}.json", rows)
    write_rows(folder / f"tri_cycle_{name}_vectors.json", roots)
    print(name, "closure", defect, "matter", sum(row[-1] for row in rows), flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    target = parser.parse_args().folder
    target.mkdir(parents=True, exist_ok=True)
    original = model.inner_model()
    frame, _ = toral_orb(original, (original.gram_l, original.gram_r), toral_data(original))
    export(move(original, frame, Y_DIRECTION), target, "split", [204, 144, 162, 160, 162, 144], 20)
    export(move(original, frame, Y_DIRECTION + 2*EXTRA), target, "mixed",
           [188, 144, 162, 32, 162, 144], 18)
