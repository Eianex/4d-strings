"""Exact momentum and polarization checks behind the quartic F obstruction."""

from itertools import combinations_with_replacement

from strings4d.cubic_mirror import CLASS_REPRESENTATIVES
from strings4d.heterotic_mirror_cubic_selection import CubicVertex, _projected_scalars
from strings4d.heterotic_mirror_hypercharge import mixed_dflat_support
from strings4d.heterotic_mirror_quartic_selection import (
    quartic_partners,
    third_holomorphic_multiplicity,
)


def test_quartic_f_sources_all_have_one_third_torus_oscillator():
    fields = tuple(CubicVertex(*v[:3]) for v in mixed_dflat_support()[:6])
    expected = {
        (0, 2, 4): (4, 0, 2, 3),
        (0, 2, 5): (1, 1, 0, 2),
        (0, 4, 5): (3, 1, 0, 1),
        (1, 2, 3): (1, 0, 2, 4),
        (2, 3, 5): (1, 1, 0, 5),
        (2, 4, 5): (1, 1, 0, 5),
    }
    observed = {}
    for indices in combinations_with_replacement(range(len(fields)), 3):
        triple = tuple(fields[i] for i in indices)
        options = quartic_partners(triple)
        if not options:
            continue
        partner, = options
        v, count, deficits = partner
        sector = CLASS_REPRESENTATIVES.index(v.spatial)
        observed[indices] = sector, v.translation, v.weight.level, count

        assert deficits == {(6, 0, 0), (0, 6, 0)}
        legs = (*triple, v)
        assert sorted(leg.spatial.third for leg in legs) == [0, 1, 1, 1]
        excited, = (leg for leg in legs if leg.weight.level)
        total = _projected_scalars(excited.spatial, excited.translation)[excited.weight]
        assert total > 0
        assert third_holomorphic_multiplicity(excited) == total

    assert observed == expected


def test_the_second_support_quartic_fails_full_gauge_momentum():
    _, a2, b, c1, _, s = (CubicVertex(*v[:3]) for v in mixed_dflat_support()[:6])
    partner, = quartic_partners((a2, b, c1))
    # There is a central external field with the same Cartan weight as S,
    # but the S vertex itself is absent once the broken Cartan is included.
    assert partner.vertex.weight == s.weight
    assert partner.vertex.spatial != s.spatial
