"""Tests for notes/leech-spacetime-plane.md (src/strings4d/leech_plane.py). Exact arithmetic."""

import pytest

from strings4d.leech_plane import (
    N1_TWISTS,
    GluedModel,
    a2_2_planes,
    binary_forms_with_exponent,
    massless_g_sector,
    nsv_degeneracy,
)


def test_only_order_4_8_and_z6ii_survive_the_exponent_test():
    allowed = {e: binary_forms_with_exponent(e) for e in set(N1_TWISTS.values())}
    assert allowed[2] == allowed[3] == allowed[7] == []
    assert allowed[4] == [(4, 0, 4)]
    assert allowed[6] == [(4, 2, 4), (6, 0, 6)]
    survivors = sorted(t for t, e in N1_TWISTS.items() if allowed[e])
    assert survivors == ["Z4 (1,1,-2)/4", "Z6-II (1,2,-3)/6", "Z8-I (1,2,-3)/8",
                         "Z8-II (1,3,-4)/8"]


@pytest.fixture(scope="module")
def planes():
    return a2_2_planes()


def test_a2_2_planes_exist_in_the_6a_fixed_lattice(planes):
    assert {d: len(v) for d, v in planes.items()} == {15552: 576, 1728: 144}


@pytest.mark.parametrize("det, d1, massless", [(15552, 1, 74), (1728, 3, 20)])
def test_glued_model_is_consistent(planes, det, d1, massless):
    u, w = planes[det][0]
    m = GluedModel(u, w)
    assert m.gram.det() == 1
    assert all(m.gram[i, i] % 2 == 0 for i in range(28))
    for k in range(1, 6):
        assert all(x.is_integer for x in m.action_in_basis(k))
    assert m.g_cubed_even()
    assert all(m.spin_quantised(k) for k in (1, 2, 3))
    assert [nsv_degeneracy(m, k) for k in (1, 2, 3)] == [d1 ** 2, d1 ** 2, 4]
    assert massless_g_sector(m) == massless
    # the plane contains the difference of the two fixed strands
    assert list(m.ku) == [0, 0, 4] + [0] * 4 + [-4] + [0] * 16
