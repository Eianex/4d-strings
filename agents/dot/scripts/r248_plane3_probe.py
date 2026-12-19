"""R248 benchmark: plane-three colour-minus-weak trace using pinned R255 code.

Run with PYTHONPATH set to src of integration51 at 19e2d40a.
The output is a truncated numerical check, not an all-orders proof.
"""

from math import fsum, pi

import numpy as np
import sympy as sp

# isort: split
from strings4d import r235_constant as r255

# isort: split
from strings4d.hidden_shift_scan import copy0_shift, shift_coordinates

# isort: split
from strings4d.niemeier_e6 import E6_CARTAN, GluedModelE6, a2_2_plane_in_component, element

# isort: split
from strings4d.niemeier_e6_shift import unbroken_factors

# isort: split
from strings4d.three_family_point import Factor

# isort: split
from strings4d.z6ii_chirality import invariant_basis


def benchmark():
    model = GluedModelE6(*a2_2_plane_in_component(element("IV"), 0), sp.eye(24))
    b1, g1 = invariant_basis(model, 1)
    shift6 = sp.zeros(1, 30)
    shift6[0, :6] = copy0_shift((3, 0, 1, 1))
    # R099 000123 in the Bourbaki rather than Astra node order.
    shift6[0, 6:12] = sp.Matrix([[0, 3, 0, 0, 1, 2]])
    shift6[0, 12:18] = sp.Matrix([[3, 0, 0, 1, 0, 0]]) * E6_CARTAN.inv()
    shift6[0, 18:24] = sp.Matrix([[0, 1, 1, 0, 0, 2]]) * E6_CARTAN.inv()
    shift = shift_coordinates((model, b1, g1, None), shift6)
    assert shift is not None
    factors = [Factor(c, rs) for c, rs in unbroken_factors(model, shift6 / 6)]
    assert [(factors[j].copy, factors[j].rank) for j in (4, 6)] == [(2, 1), (2, 2)]
    forms = np.zeros((3, 30))
    for j, i in enumerate((4, 6)):
        forms[j, :24] = factors[i].pos[0].astype(float) / 6
    return model, shift, forms


def check():
    model, shift, forms = benchmark()
    lat = r255.plane3_lattice(model, shift)
    assert (lat["det"], len(lat["untwisted"]), len(lat["twisted"])) == (9, 12, 108)
    fd = r255.FundamentalDomain()
    coeff = r255.right_constant()
    assert abs(coeff + 3) < 1e-12
    for cap in (2, 3, 4):
        ser = r255.coset_series(lat, forms, cap, cap)
        blocks = r255.sector_terms(ser, coeff, cap + 1)
        totals = []
        for j, block in enumerate(blocks):
            d = {k: (v[1][1, 1] - v[1][0, 0]) / 4 for k, v in block.items()}
            size = max(max(abs(v[1][i, i]) / 4 for i in (0, 1)) for v in block.values())
            assert size > 1
            rel = max(map(abs, d.values())) / size
            assert rel < 1e-12
            massless = block.get((0, 0))
            if j == 0:
                assert massless is not None
                assert all(abs(massless[1][i, i] / 4 - 4.5) < 1e-10 for i in (0, 1))
            else:
                assert massless is None or all(abs(massless[1][i, i]) < 1e-10 for i in (0, 1))
            totals.append(
                fsum((v * fd(*k, 1)).real for k, v in d.items() if k != (0, 0)) / (12 * pi)
            )
            print(cap, j, "relative difference", rel, "normalised integral", totals[-1])
        assert all(abs(t) < 1e-12 for t in totals)


if __name__ == "__main__":
    check()
