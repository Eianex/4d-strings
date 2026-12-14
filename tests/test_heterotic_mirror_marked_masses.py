"""Rotationally refined masses and fixed-point selection of the marked legs."""

from collections import Counter
from itertools import product

from strings4d.cubic_mirror import CLASS_REPRESENTATIVES
from strings4d.heterotic_mirror_cubic_selection import (
    CubicVertex,
    _projected_scalars,
    marked_yukawa_vertices,
)
from strings4d.heterotic_mirror_hypercharge import mixed_dflat_support
from strings4d.heterotic_mirror_marked_masses import marked_mass_partners, scalar_rotation_weights
from strings4d.heterotic_mirror_marked_orbits import commuting_fixed_lifts, marked_fixed_orbits


def test_rotation_eigenspaces_reconstruct_all_projected_scalar_weights():
    for g, a in product(CLASS_REPRESENTATIVES, range(3)):
        combined: Counter = Counter()
        for phase in range(3):
            combined.update(scalar_rotation_weights(g, a, phase))
        assert combined == _projected_scalars(g, a)


def test_all_degree_mass_constraints_on_the_three_marked_legs():
    records = []
    for leg, phase in zip(marked_yukawa_vertices(), (0, 1, 2), strict=True):
        assert scalar_rotation_weights(leg.spatial, leg.translation, phase)[leg.weight] > 0
        partners = marked_mass_partners(leg, phase)
        assert all(p.vertex.translation == 0 for p in partners)
        records.append(sorted(
            (p.minimum_degree, CLASS_REPRESENTATIVES.index(p.vertex.spatial),
             p.vertex.weight.level, p.rotation, p.multiplicity)
            for p in partners
        ))
    assert records == [
        [(5, 8, 1, 0, 1)],
        [(3, 1, 2, 1, 4), (3, 4, 2, 1, 3)],
        [(3, 8, 1, 0, 1), (6, 6, 0, 1, 1), (6, 6, 3, 1, 3)],
    ]


def test_a_marked_middle_flavour_off_the_origin_has_yukawa_lifts_and_no_s_mass_lifts():
    p, q, u = marked_yukawa_vertices()
    p_orbit, = marked_fixed_orbits(p, 1)
    u_orbit, = marked_fixed_orbits(u, -1)
    assert p_orbit.sites == ((0,) * 6,)
    assert p_orbit.inversion_phase == u_orbit.inversion_phase == 0
    assert u_orbit.rotation_phase == 4
    q_orbits = marked_fixed_orbits(q, 1)
    exchanged = [orbit for orbit in q_orbits if orbit.inversion_phase is None]
    left, right = exchanged
    assert left.inverted_sites == right.sites
    assert right.inverted_sites == left.sites
    off_origin = set(left.sites + right.sites)
    assert all(any(site[:4]) and any(site[4:]) for site in off_origin)

    lifts = commuting_fixed_lifts((p, q, u))
    selected = {labels: count for labels, count in lifts.items()
                if labels[0] in p_orbit.sites and labels[1] in off_origin
                and labels[2] in u_orbit.sites}
    assert len(selected) == 12
    assert set(selected.values()) == {3}
    s = CubicVertex(*mixed_dflat_support()[5][:3])
    s_orbits = marked_fixed_orbits(s, 1)
    origin, = (orbit for orbit in s_orbits if orbit.sites == ((0,) * 6,))
    assert origin.inversion_phase == 0
    conjugate = s._replace(spatial=s.spatial.inverse().compose(q.spatial.inverse()))
    assert q.spatial.compose(s.spatial).compose(conjugate.spatial).order == 1
    mass_lifts = commuting_fixed_lifts((q, s, conjugate))
    assert mass_lifts
    assert all(labs[0] not in off_origin for labs in mass_lifts)
