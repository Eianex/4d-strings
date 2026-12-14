"""The all-degree transverse selection is an exact finite charge check."""

from collections import Counter
from itertools import product

import sympy as sp

from strings4d.cubic_mirror import CLASS_REPRESENTATIVES
from strings4d.heterotic_mirror import ramond_ground_spins
from strings4d.heterotic_mirror_cubic_selection import (
    CubicVertex,
    _projected_scalars,
    cubic_partners,
)
from strings4d.heterotic_mirror_hypercharge import MIXED_DFLAT_FRAME, mixed_dflat_support
from strings4d.heterotic_mirror_six_a import _shift
from strings4d.heterotic_mirror_transverse import third_rotation_weights, transverse_f_sources


def test_third_rotation_refines_the_even_sector_scalar_census():
    for g, a in product(CLASS_REPRESENTATIVES[1:6], range(3)):
        combined: Counter = Counter()
        for phase in range(3):
            combined.update(third_rotation_weights(g, a, phase))
        assert combined == _projected_scalars(g, a)
        for spin in ramond_ground_spins(_shift(g, False).right):
            assert spin[2] + 3 == 2 * g.third


def test_a_compensating_cartan_makes_all_vevs_neutral_under_the_third_rotation():
    fields = mixed_dflat_support()[:6]
    oriented = [MIXED_DFLAT_FRAME.orient(v.weight.visible) for v in fields]
    rows = sp.Matrix([(left[1], *right, *spectator) for _, left, right, spectator in oriented])
    assert rows * sp.Matrix([2, -1, -2, -2, 0]) == sp.Matrix([-1, -1, 0, -1, -1, 2])


def test_only_the_two_cubic_source_flavours_can_source_a_transverse_f_term():
    fields = mixed_dflat_support()
    a1, c2 = (CubicVertex(*fields[i][:3]) for i in (0, 4))
    partner, = cubic_partners(a1, c2)
    assert transverse_f_sources() == {partner: 2}
