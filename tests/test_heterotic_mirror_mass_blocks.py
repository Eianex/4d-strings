"""Exact sixth-rotation census and mass-block bounds in the marked channel."""

from collections import Counter
from itertools import product

from strings4d.cubic_mirror import CLASS_REPRESENTATIVES, IDENTITY
from strings4d.heterotic_mirror_cubic_selection import CubicVertex, marked_yukawa_vertices
from strings4d.heterotic_mirror_hypercharge import MIXED_DFLAT_FRAME, mixed_dflat_support
from strings4d.heterotic_mirror_marked_masses import (
    _combined_weight,
    marked_mass_partners,
    scalar_rotation_weights,
)
from strings4d.heterotic_mirror_mass_blocks import (
    ResidualCharge,
    charged_mass_block,
    residual_charge,
    sixth_rotation_weights,
)
from strings4d.heterotic_mirror_transverse import _transverse_base_powers
from strings4d.heterotic_mirror_wilson import WilsonWeight
from strings4d.lie_weights import cartan_a, weights_cartan


def test_sixth_rotation_refines_the_twisted_third_rotation_counts():
    for g, a, phase in product(CLASS_REPRESENTATIVES[1:], range(3), range(3)):
        merged = Counter(sixth_rotation_weights(g, a, phase))
        merged.update(sixth_rotation_weights(g, a, phase + 3))
        assert merged == scalar_rotation_weights(g, a, phase)


def test_inversion_even_vevs_preserve_the_compensated_charges():
    counts = []
    for field, phase in zip(mixed_dflat_support()[:6], (0, 0, 0, 0, 0, 1), strict=True):
        vertex = CubicVertex(*field[:3])
        counts.append(sixth_rotation_weights(field.spatial, field.translation, phase)[field.weight])
        assert residual_charge(vertex, phase) == ResidualCharge((0,) * 11, 0, 0, 0, 0)
    assert counts == [4, 2, 1, 2, 2, 2]


def test_two_marked_mass_blocks_have_an_unpaired_mode_at_every_degree():
    dimensions = []
    for leg, phase, copies in zip(marked_yukawa_vertices(), (0, 4, 2), (1, 2, 1), strict=True):
        assert sixth_rotation_weights(leg.spatial, leg.translation, phase)[leg.weight] == copies
        same, opposite = charged_mass_block(leg, phase)
        assert any(row.vertex == leg and row.phase == phase for row in same)
        dimensions.append(tuple(sum(row.multiplicity for row in side) for side in (same, opposite)))
    assert dimensions == [(2, 1), (4, 4), (2, 1)]


def test_first_primitive_mass_monomials_and_the_affine_companion_order():
    primitive = marked_yukawa_vertices()[0]
    same, opposite = charged_mass_block(primitive, 0)
    original, affine = sorted(same, key=lambda row: row.vertex.translation)
    (partner,) = opposite
    assert original.vertex == primitive
    assert (affine.vertex.translation, partner.vertex.translation) == (1, 0)
    for row, expected_base, expected_degree in (
        (original, (0, 0, 0, 0, 0, -1), 5),
        (affine, (0, 0, -1, 0, 0, -1), 4),
    ):
        total = _combined_weight(row.vertex.weight, partner.vertex.weight)
        assert _transverse_base_powers(total) == expected_base
        found = marked_mass_partners(row.vertex, row.phase % 3)
        assert {candidate.minimum_degree for candidate in found} == {expected_degree}


def test_only_the_opposite_middle_block_contains_a_broken_root_goldstone():
    selected = {
        charge for leg, phase in zip(marked_yukawa_vertices(), (0, 4, 2), strict=True)
        for charge in (residual_charge(leg, phase), residual_charge(leg, phase).mass_partner())
    }
    middle = residual_charge(marked_yukawa_vertices()[1], 4)
    roots = weights_cartan(cartan_a(2), (1, 1))
    found = {}
    for factor, (root, _) in product(range(4), roots):
        if not any(root):
            continue
        visible = [(0, 0)] * 4
        visible[factor] = root
        weight = WilsonWeight((0,) * 6, MIXED_DFLAT_FRAME.restore(tuple(visible)), 0, 0)
        charge = residual_charge(CubicVertex(IDENTITY, 0, weight), 0)
        if charge in selected:
            found[factor, root] = charge
    assert found == {(3, (1, -2)): middle.mass_partner()}

    # The lowering root acts on the S triplet, with no possible target
    # among the other five VEV weights in their corresponding sectors.
    targets = []
    for field, phase in zip(mixed_dflat_support()[:6], (0, 0, 0, 0, 0, 1), strict=True):
        visible = list(MIXED_DFLAT_FRAME.orient(field.weight.visible))
        a, b = visible[3]
        visible[3] = a + 1, b - 2
        weight = field.weight._replace(visible=MIXED_DFLAT_FRAME.restore(tuple(visible)))
        targets.append(sixth_rotation_weights(field.spatial, field.translation, phase)[weight])
    assert targets == [0, 0, 0, 0, 0, 2]
