"""Flavoured cubes that orient the middle and upper marked mass blocks."""

from collections import Counter
from fractions import Fraction
from itertools import product

import sympy as sp

from strings4d.cubic_mirror import IDENTITY
from strings4d.heterotic_mirror import _dot, ramond_ground_spins
from strings4d.heterotic_mirror_cubic_selection import (
    CubicVertex,
    _conjugates,
    cubic_partners,
    marked_yukawa_vertices,
)
from strings4d.heterotic_mirror_hypercharge import mixed_dflat_support
from strings4d.heterotic_mirror_marked_orbits import (
    _marked_phase,
    marked_fixed_orbits,
    marked_gauge_momenta,
    space_group_fixed_lifts,
)
from strings4d.heterotic_mirror_mass_blocks import charged_mass_block
from strings4d.heterotic_mirror_six_a import ABELIAN_GENERATOR, REFLECTION_ROOT
from strings4d.heterotic_mirror_wilson import _wilson_shift

_ORIGIN = (0,) * 6


def _inversion_flavours(vertex, parity):
    groups = set()
    for orbit in marked_fixed_orbits(vertex, 1):
        if orbit.inversion_phase == parity:
            groups.add(frozenset(orbit.sites))
        if orbit.inversion_phase is None:
            groups.add(frozenset((*orbit.sites, *orbit.inverted_sites)))
    return tuple(sorted(groups, key=sorted))


def _ramond(vertex):
    twist = _wilson_shift(vertex.spatial, vertex.translation, bool(vertex.spatial.exchange)).right
    spin, = ramond_ground_spins(twist)
    return spin


def test_only_the_origin_flavour_of_the_middle_leg_pairs_at_cubic_order():
    s = CubicVertex(*mixed_dflat_support()[5][:3])
    q = marked_yukawa_vertices()[1]
    same, opposite = charged_mass_block(q, 4)
    found = []
    for i, j in product(range(len(same)), range(len(opposite))):
        left, right = same[i].vertex, opposite[j].vertex
        if s not in cubic_partners(left, right):
            continue
        rotations = product(_conjugates(left.spatial), _conjugates(right.spatial))
        for a, b in rotations:
            if a.compose(b).compose(s.spatial) != IDENTITY:
                continue
            terms = (left._replace(spatial=a), right._replace(spatial=b), s)
            charges = tuple(map(sum, zip(*(_ramond(v) for v in terms), strict=True)))
            if charges != (-3, -3, -3):
                continue
            gauge = (sum(marked_gauge_momenta(v, False), ()) for v in terms)
            assert tuple(map(sum, zip(*gauge, strict=True))) == (0,) * 16
            assert all(_marked_phase(v, IDENTITY, 1, 1) == 0 for v in terms)
            flavours = product(_inversion_flavours(left, 3), _inversion_flavours(right, 0))
            for left_sites, right_sites in flavours:
                lifts = space_group_fixed_lifts(terms, (left_sites, right_sites, {_ORIGIN}))
                if lifts:
                    found.append((i, j, lifts))

    third_a = (sp.Rational(1, 3), sp.Rational(2, 3))
    third_b = third_a[::-1]
    assert found == [(0, 1, {
        ((*_ORIGIN[:4], *third_a), (*_ORIGIN[:4], *third_b), _ORIGIN): 3,
        ((*_ORIGIN[:4], *third_b), (*_ORIGIN[:4], *third_a), _ORIGIN): 3,
    })]


def test_upper_companion_lifts_to_a_fermion_and_its_derivative_in_the_gauge_cover():
    s = CubicVertex(*mixed_dflat_support()[5][:3])
    marked = marked_yukawa_vertices()[2]
    same, opposite = charged_mass_block(marked, 2)
    primitive, = (row.vertex for row in same if row.vertex.spatial.order == 6)
    partner, = (row.vertex for row in opposite)
    assert s not in cubic_partners(marked, partner)
    assert s in cubic_partners(primitive, partner)
    conjugate = primitive.spatial.compose(s.spatial).inverse()
    assert conjugate in _conjugates(partner.spatial) and conjugate != partner.spatial
    partner = partner._replace(spatial=conjugate)
    ordered = (primitive, s, partner)
    momenta = tuple(marked_gauge_momenta(v, bool(v.spatial.exchange)) for v in ordered)
    assert tuple(map(sum, zip(*(p[1] for p in momenta), strict=True))) == (0,) * 8

    coordinates = []
    for first, _ in momenta:
        r = Fraction(_dot(first, REFLECTION_ROOT), 12)
        t = Fraction(_dot(first, ABELIAN_GENERATOR), 36)
        assert tuple(6 * (r * a + t * b) for a, b in
                     zip(REFLECTION_ROOT, ABELIAN_GENERATOR, strict=True)) == first
        coordinates.append((r, t))
    assert coordinates == [(Fraction(-1, 4), Fraction(-1, 4)),
                           (Fraction(1, 3), 0), (Fraction(-3, 4), Fraction(1, 4))]

    # Use n_r and the conjugate of n_r^-1, with opposite auxiliary U(1) charges.
    # For cover z = t^2 the base weight is h_cover/2 + 1/16 at a branch.
    weights = []
    for (r, _), charge in zip((coordinates[0], coordinates[2]), (1, -1), strict=True):
        ui, uj = Fraction(charge, 2) + r, Fraction(charge, 2) - r
        weights.append(ui * ui + uj * uj - Fraction(1, 8))
    assert weights == [Fraction(1, 2), Fraction(3, 2)]

    spins = tuple(_ramond(v) for v in ordered)
    right_cover = (Fraction(sum(spins[0][:2]), 6),
                   Fraction(sum(spins[1][:2]) + 6, 6),
                   Fraction(sum(spins[2][:2]), 6))
    assert right_cover == (Fraction(-1, 6), Fraction(2, 3), Fraction(-1, 2))
    assert sum(right_cover) == 0

    orbits = marked_fixed_orbits(partner, 0)
    orbit, = (o for o in orbits if o.rotation_phase == 2)
    units = ((1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1))
    # Multiply the primitive displacement by (1 - omega²)/2.
    shortest = Counter((0, 0, 0, 0, sp.Rational((2 * a - b) % 2, 2),
                        sp.Rational((a + b) % 2, 2)) for a, b in units)
    assert shortest == {site: 2 for site in orbit.sites}
    assert space_group_fixed_lifts(ordered, ({_ORIGIN}, {_ORIGIN}, set(orbit.sites))) == {
        (_ORIGIN, _ORIGIN, site): 3 for site in orbit.sites
    }
