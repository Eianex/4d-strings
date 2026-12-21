"""Regenerate the A29 daughter and order-three data with the pins in tri-cycle-mixing.md.

Run separately from the fast tests. The orbit engine and toral basis come from
the two public revisions in that note, neither imported into the Astra branch.
"""
import json
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from itertools import product
from pathlib import Path

import sympy as sp
from opus_a29_adjoint_boost import deformation
from opus_a29_full_cartan import fermions, toral_data, toral_orb

from strings4d import front_a3 as engine
from strings4d import front_a29 as model


def sixths(x):
    assert 6*x == int(6*x)
    return int(6*x)


def labels(q):
    return [sixths(x) for x in q]


def compare_traces(parent, daughter, projection):
    """Match the nine massless traces before any final order-two projection."""
    worst = 0.0
    for a, b in product(range(3), repeat=2):
        residual = defaultdict(complex, daughter.expand(2*a, 2*b))
        for (q, p, h), z in parent.expand(a, b).items():
            residual[tuple(map(Fraction, projection * sp.Matrix(q))), p, h] -= z
        worst = max(worst, max(map(abs, residual.values()), default=0.0))
    assert worst < 1e-8, worst
    return worst


def write_rows(path, rows):
    path.write_text("[\n" + ",\n".join("  " + json.dumps(row) for row in rows) + "\n]\n")


def export(old, data, folder, name):
    g, shift, angles = data
    final, _ = toral_orb(old, (old.gram_l, old.gram_r), data)
    # Keep the spin lift. In particular 2*v[3] = -1, not zero.
    parent = engine.Orbifold(3, old.gram_l, old.gram_r, g**2, [2*x for x in shift],
                              [2*x for x in angles], [2*x for x in old.phiR],
                              [2*x for x in old.v])
    gram = old.gram_l - old.gram_r
    projection = final.I.basis * gram * parent.I.basis.T * parent.I.Ginv
    assert projection * parent.I.basis == final.I.basis
    defect = parent.closure_defect()
    assert defect < 1e-10
    trace_error = compare_traces(parent, final, projection)
    spec = engine.spectrum(parent)
    assert engine.supersymmetries(parent, spec) == 2
    print(name, "parent closure", defect, "even trace error", trace_error, flush=True)
    records = []
    for k, sector in spec.items():
        for (q, h, p), n in sector.items():
            if h[0] not in (Fraction(1, 2), 1):
                continue
            if not k and labels(h) not in ([6, 0, 0, 0], [3, -3, -3, 3], [3, 3, 3, 3]):
                continue
            reduced = labels(projection * sp.Matrix(q))
            records.append([k, reduced, labels(h), sixths(p), int(n), labels(q)])
    write_rows(folder / f"tri_cycle_{name}_parent.json", sorted(records))
    matter = [[k, labels(q), labels(h), sixths(p), int(n)]
              for k, q, h, p, n in fermions(engine.spectrum(final))]
    write_rows(folder / f"tri_cycle_{name}.json", matter)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    target = parser.parse_args().folder
    target.mkdir(parents=True, exist_ok=True)
    original = model.inner_model()
    toral = toral_data(original)
    export(original, toral, target, "full")
    boosted, _, _ = deformation(original)
    export(boosted, toral, target, "boost")
