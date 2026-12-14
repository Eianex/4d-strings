"""Finite cubic source checks for the mixed-hypercharge direction."""

from collections import Counter
from functools import reduce
from itertools import combinations_with_replacement, product

from strings4d.cubic_mirror import CLASS_REPRESENTATIVES, IDENTITY, Holonomy
from strings4d.heterotic_mirror import ramond_ground_spins
from strings4d.heterotic_mirror_cubic_selection import (
    CentralCubicOrbit,
    CubicVertex,
    _charges,
    _conjugates,
    central_cubic_orbits,
    cubic_partners,
    marked_yukawa_vertices,
)
from strings4d.heterotic_mirror_hypercharge import mixed_dflat_support
from strings4d.heterotic_mirror_six_a import _shift


def test_six_field_support_has_one_cubic_source_with_two_external_copies():
    fields = tuple(CubicVertex(*v[:3]) for v in mixed_dflat_support()[:6])
    sources = {}
    for i, j in combinations_with_replacement(range(len(fields)), 2):
        partners = cubic_partners(fields[i], fields[j])
        if partners:
            sources[i, j] = partners
    assert set(sources) == {(0, 4)}
    partner, = sources[0, 4]
    assert sources[0, 4][partner] == 2
    assert partner.spatial == CLASS_REPRESENTATIVES[1]
    assert partner.translation == 1
    assert partner.weight.level == 0


def test_the_cubic_source_has_two_common_fixed_point_orbits():
    assert Counter(central_cubic_orbits()) == {
        CentralCubicOrbit(6, (True, False, False), True): 3,
        CentralCubicOrbit(3, (True, True, True), True): 1,
        CentralCubicOrbit(6, (True, True, True), True): 1,
    }


def test_possible_masses_of_marked_legs_in_the_six_field_support():
    fields = tuple(CubicVertex(*v[:3]) for v in mixed_dflat_support()[:6])
    legs = marked_yukawa_vertices()
    masses = {}
    for field, leg in product(range(len(fields)), range(len(legs))):
        partners = cubic_partners(fields[field], legs[leg])
        if partners:
            masses[field, leg] = partners
    assert set(masses) == {(3, 1), (4, 1), (5, 1), (5, 2)}
    for field in (3, 4, 5):
        partner, = masses[field, 1]
        assert all(v.spatial.third == 1 and not v.spatial.exchange
                   for v in (fields[field], legs[1], partner))
        assert partner.weight.level == (2 if field == 5 else 0)
    partner, = masses[5, 2]
    assert masses[5, 2][partner] == 2
    assert partner.spatial == CLASS_REPRESENTATIVES[8]
    assert all((v.spatial, v.translation, v.weight.level) !=
               (leg.spatial, leg.translation, leg.weight.level)
               for v, leg in product(fields, legs))


def test_two_support_quartics_pass_the_finite_holonomy_and_h_momentum_checks():
    a1, a2, b, c1, c2, s = mixed_dflat_support()[:6]
    for fields in ((a1, b, c2, s), (a2, b, c1, s)):
        assert not any(sum(col) for col in zip(*(_charges(v.weight) for v in fields), strict=True))
        assert sum(v.translation for v in fields) % 3 == 0
        picture_changes = set()
        for gs in product(*(_conjugates(v.spatial) for v in fields)):
            if reduce(Holonomy.compose, gs, IDENTITY) != IDENTITY:
                continue
            spins = [ramond_ground_spins(_shift(g, False).right) for g in gs]
            for ss in product(*spins):
                picture_changes.add(tuple(6 + sum(col) for col in zip(*ss, strict=True)))
        assert picture_changes == {(6, 0, 0), (0, 6, 0)}
