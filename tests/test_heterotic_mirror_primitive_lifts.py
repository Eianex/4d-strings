"""Ordered space-group lifts for the first two primitive mass orders."""

from functools import reduce
from itertools import product

import sympy as sp

from strings4d.cubic_mirror import ELEMENTS, IDENTITY, Holonomy
from strings4d.e8_lattice import shifted_e8_momenta
from strings4d.heterotic_mirror import bosonic_twist_weight, ramond_ground_spins
from strings4d.heterotic_mirror_cubic_selection import (
    CubicVertex,
    _conjugates,
    cubic_partners,
    marked_yukawa_vertices,
)
from strings4d.heterotic_mirror_hypercharge import mixed_dflat_support
from strings4d.heterotic_mirror_marked_orbits import marked_fixed_orbits, space_group_fixed_lifts
from strings4d.heterotic_mirror_mass_blocks import charged_mass_block
from strings4d.heterotic_mirror_wilson import _weight, _wilson_shift, hexagonal_rotation


def _conjugate_sites(sites, representative, image):
    if representative == image:
        return sites
    conjugator = next(h for h in ELEMENTS
                      if h.compose(representative).compose(h.inverse()) == image)
    action = hexagonal_rotation(conjugator)
    return {tuple(x % 1 for x in sp.Matrix([point]) * action) for point in sites}


def _count_patterns(vertices, sites):
    counts = []
    choices = ((vertices[0].spatial,), *(_conjugates(v.spatial) for v in vertices[1:]))
    for rotations in product(*choices):
        if reduce(Holonomy.compose, rotations, IDENTITY) != IDENTITY:
            continue
        moved = tuple(v._replace(spatial=g) for v, g in zip(vertices, rotations, strict=True))
        targets = tuple(_conjugate_sites(sites[v], v.spatial, g)
                        for v, g in zip(vertices, rotations, strict=True))
        counts.append(sum(space_group_fixed_lifts(moved, targets).values()))
    return sorted(counts)


def test_leading_primitive_mass_monomials_have_affine_lifts_away_from_common_cubic_sites():
    primitive = marked_yukawa_vertices()[0]
    same, opposite = charged_mass_block(primitive, 0)
    p0, p1 = (row.vertex for row in sorted(same, key=lambda row: row.vertex.translation))
    (partner,) = (row.vertex for row in opposite)
    a1, a2, b, c1, c2, _ = (CubicVertex(*v[:3]) for v in mixed_dflat_support()[:6])
    (source,) = cubic_partners(a1, c2)
    common = {point for orbit in marked_fixed_orbits(source, 0) for point in orbit.sites}

    sites = {}
    for vertex in (p0, p1, partner, a1, a2, b, c1, c2):
        orbits = marked_fixed_orbits(vertex, vertex.spatial.exchange)
        if vertex in (a1, a2):
            orbits = tuple(o for o in orbits if o.inversion_phase == 0
                           and not any(o.sites[0][4:]))
        points = {point for orbit in orbits for point in orbit.sites}
        sites[vertex] = points - common if vertex == a1 else points
    assert len(sites[a1]) == 2
    assert sites[p0] == sites[partner] == {(0,) * 6}
    assert len(sites[p1]) == 1 and (0,) * 6 not in sites[p1]

    patterns = ((p1, partner, a1, c2), (p1, partner, a2, c1),
                (p0, partner, a1, b, c2), (p0, partner, a2, b, c1))
    assert [_count_patterns(vertices, sites) for vertices in patterns] == [
        [162], [81, 81], [1458, 1458], [243, 243, 243, 243],
    ]


def test_commuting_quartic_has_full_neutrality_and_one_picture_change_on_the_symmetric_plane():
    primitive = marked_yukawa_vertices()[0]
    same, opposite = charged_mass_block(primitive, 0)
    (affine,) = (row.vertex for row in same if row.vertex.translation == 1)
    (partner,) = (row.vertex for row in opposite)
    support = mixed_dflat_support()
    a1, c2 = (CubicVertex(*support[i][:3]) for i in (0, 4))
    momenta = []
    scalar_h = []
    for v in (affine, partner, a1, c2):
        twist, first, second = _wilson_shift(v.spatial, v.translation, True)
        (spin,) = ramond_ground_spins(twist)
        scalar_h.append(tuple(x + 3 for x in spin))
        bound = 72 - bosonic_twist_weight(twist) - 12 * v.weight.level
        (momentum,) = (
            p + q for p, n in shifted_e8_momenta(first, bound)
            for q, m in shifted_e8_momenta(second, bound - n)
            if n + m == bound and _weight(p, q, v.weight.level) == v.weight
        )
        momenta.append(momentum)
    assert tuple(map(sum, zip(*momenta, strict=True))) == (0,) * 16
    assert scalar_h == [(4, 1, 1), (4, 1, 1), (2, 2, 2), (2, 2, 2)]
    assert tuple(sum(column) - 6 for column in zip(*scalar_h, strict=True)) == (6, 0, 0)
