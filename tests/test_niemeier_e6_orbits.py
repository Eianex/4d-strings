"""Frame-shape combinations of N(E6^4) and centraliser orbits of the shift cosets (exact)."""

import pytest

from strings4d.niemeier_e6_orbits import (
    centraliser_orbits,
    frame_shape_combinations,
    visible_candidates,
    weyl_group_e6,
    weyl_profiles,
)


def test_weyl_e6_classes_and_6a_combinations():
    assert len(weyl_group_e6()) == 51840
    # 25 characteristic polynomials = the 25 conjugacy classes of W(E6)
    assert len(weyl_profiles()) == 25
    assert len(frame_shape_combinations()) == 27
    vis = [sorted(dict(p).items() for p in c) for c in visible_candidates()]
    iv = sorted(d.items() for d in ({1: 2, 2: 2, 6: 1}, {1: 6}, {2: 2, 3: 1, 6: 1}, {3: 3}))
    v = sorted(d.items() for d in ({1: 2, 2: 4}, {1: 6}, {3: 1, 6: 2}, {3: 3}))
    assert sorted(vis) == sorted([iv, v])


@pytest.mark.parametrize("name", ["IV", "V"])
def test_four_inequivalent_shift_models(name):
    orbits = centraliser_orbits(name)
    assert [(o, n) for o, n, _ in orbits] == [(1, 1), (2, 27), (3, 80), (6, 2160)]
