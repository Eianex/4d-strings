"""Discrete F selection for the eight-field mixed-hypercharge direction."""

from functools import reduce
from itertools import product

from strings4d.cubic_mirror import CLASS_REPRESENTATIVES, IDENTITY, Holonomy
from strings4d.heterotic_mirror import ramond_ground_spins
from strings4d.heterotic_mirror_cubic_selection import CubicVertex, cubic_partners
from strings4d.heterotic_mirror_hypercharge import mixed_dflat_support
from strings4d.heterotic_mirror_marked_orbits import marked_fixed_orbits
from strings4d.heterotic_mirror_mass_blocks import sixth_rotation_weights
from strings4d.heterotic_mirror_six_a import _shift
from strings4d.heterotic_mirror_t_breaking import TBreakingSource, t_breaking_f_sources


def test_inversion_odd_s_and_the_unique_two_hidden_charged_vevs():
    support = mixed_dflat_support()
    for field in support[5:]:
        assert sixth_rotation_weights(field.spatial, field.translation, 4)[field.weight] == 1
    s = CubicVertex(*support[5][:3])
    paired = [o for o in marked_fixed_orbits(s, 1) if o.inversion_phase is None]
    left, right = paired
    assert left.inverted_sites == right.sites and right.inverted_sites == left.sites


def test_hidden_breaking_is_cubic_flat_and_has_only_half_turn_quartic_candidates():
    support = mixed_dflat_support()
    a1, c2 = (CubicVertex(*support[i][:3]) for i in (0, 4))
    (partner,) = cubic_partners(a1, c2)
    sources = t_breaking_f_sources()
    assert [s for s in sources if s.degree == 3] == [TBreakingSource(3, partner, 0, 2)]
    quartics = [s for s in sources if s.degree == 4]
    assert len(quartics) == 2
    assert {s.vertex.weight.abelian for s in quartics} == {-9, 9}
    for _, v, phase, multiplicity in quartics:
        assert (v.spatial, v.translation, v.weight.level) == (CLASS_REPRESENTATIVES[6], 0, 3)
        assert not any(v.weight.hidden) and not any(map(any, v.weight.visible))
        assert (phase, multiplicity) == (1, 3)


def test_quartic_half_turns_require_a_nontrivial_flat_cover_holonomy():
    half_turns = tuple(Holonomy(a, -a % 3, 0, 1) for a in range(3))
    pairs = set()
    for tail in product(half_turns, repeat=3):
        rotations = half_turns[:1] + tail
        if reduce(Holonomy.compose, rotations, IDENTITY) != IDENTITY:
            continue
        a, b, c, _ = rotations
        pairs.add((a.compose(b).first, b.compose(c).first))
    assert pairs == set(product(range(3), repeat=2))

    # Common-axis branches have (-1, 1, 1) units of H momentum left
    # after choosing two fermions, too many for a single picture change.
    (spin,) = ramond_ground_spins(_shift(half_turns[0], True).right)
    assert tuple(4 * q + 6 for q in spin) == (-6, 6, 6)
