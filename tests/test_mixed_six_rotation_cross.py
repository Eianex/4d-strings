"""Separate exact crossed orbit counting from the twisted label action."""

from collections import Counter
from itertools import product

from sympy import eye

from strings4d.mixed_six_modules import fixed_lattice
from strings4d.mixed_six_rotation import (
    chiral_shifts,
    commuting_lift_phases,
    rotation_candidates,
)
from strings4d.mixed_six_rotation_cross import (
    even_label_representatives,
    order_three_cross_character,
    rotation_torus_orbits,
)
from strings4d.mixed_six_rotation_level import product_phase
from strings4d.z6ii_chirality import model
from test_mixed_six_rotation import CERTIFICATES


def test_four_independent_orbits_share_one_spatial_seed():
    orbits = list(rotation_torus_orbits())
    assert sum(map(len, orbits)) == 324
    assert len(set.union(*orbits)) == 324
    independent = {}
    cyclic = []
    for orbit in orbits:
        types = {((a * d - b * c) % 3, bool(a % 2 or c % 2)) for a, b, c, d in orbit}
        assert len(types) == 1
        ((det, odd),) = types
        if det:
            assert (det, odd) not in independent
            independent[det, odd] = orbit
        else:
            cyclic.append(len(orbit))
    assert Counter(cyclic) == {1: 1, 3: 1, 8: 4, 24: 4}
    assert sorted(map(len, independent.values())) == [24, 24, 72, 72]
    assert all(
        sum((2, 1, c, 0) in orbit for c in (1, 2, 4, 5)) == 1 for orbit in independent.values()
    )


def test_order_three_insertion_even_affine_character():
    m = model(1728)
    g, gram = m.action_in_basis(), m.gram
    g2, fixed = g**2, fixed_lattice(g)
    shifts = chiral_shifts(m)
    seen = []
    for t in rotation_candidates(m, CERTIFICATES):
        lifts = [
            (s, commuting_lift_phases(gram, g, t, h))
            for s, h in shifts.items()
            if all(q.is_integer for q in (h * t - h) * gram * fixed.T)
        ]
        for a, b in product((2, 4), (1, 2)):
            twist = g**a * t**b
            rows = even_label_representatives(gram, twist, g)
            diff = eye(g.rows) - twist
            relation = next(diff.row(i) for i in range(diff.rows) if any(diff.row(i)))
            rows_with_control = rows.col_join(rows.row(0) + relation)
            for s, (pg, pt) in lifts:
                chars = order_three_cross_character(
                    gram,
                    twist,
                    g2,
                    lambda y, t=t, a=a, b=b, pg=pg, pt=pt: product_phase(y, g, t, a, b, pg, pt),
                    lambda x, pg=pg: (pg(x) + pg(x * g)) % 1,
                    rows_with_control,
                )
                assert chars[-1] == chars[0]
                assert all((3 * phase).is_integer for phase in chars)
                seen.append((a, b, s, bool(any(chars))))
    trivial = {(0, 1, 1, 0, 0, 2), (0, 2, 2, 0, 0, 1)}
    assert len(seen) == len(set(seen)) == 32
    assert {s for _, _, s, nontrivial in seen if not nontrivial} == trivial
    assert {s for _, _, s, nontrivial in seen if nontrivial} == set(shifts) - trivial
