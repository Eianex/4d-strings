"""Exact branching and scalar-moment checks for the Wilson-line mirror."""

from fractions import Fraction

import sympy as sp

from strings4d.cubic_mirror import CLASS_REPRESENTATIVES
from strings4d.heterotic_mirror_hypercharge import (
    MIXED_DFLAT_FRAME,
    MIXED_HYPERCHARGE,
    TRINIFICATION_FRAMES,
    canonical_neutral_left_charges,
    hypercharge_level,
    mixed_dflat_support,
    standard_model_chiral_index,
    standard_model_multiplets,
    standard_model_weight,
)
from strings4d.heterotic_mirror_six_a import _shift
from strings4d.heterotic_mirror_wilson import WilsonWeight, _weight, projected_wilson_weights
from strings4d.lie_weights import dim_a

SM_FAMILY = (
    (((1, 0), (1,)), 1),
    (((0, 1), (0,)), -4),
    (((0, 1), (0,)), 2),
    (((0, 0), (1,)), -3),
    (((0, 0), (0,)), 6),
)


def test_all_regular_frames_have_eight_net_canonical_families_and_a_d_term_obstruction():
    assert hypercharge_level() == Fraction(5, 3)
    for frame in TRINIFICATION_FRAMES:
        index = standard_model_chiral_index(frame)
        assert tuple(index[multiplet] for multiplet in SM_FAMILY) == (8, 8, 8, 8, 8)
        # Includes all possible scalar VEVs and can include additional zero weights.
        assert canonical_neutral_left_charges(frame) == {0: 110, -2: 16}


def test_mixed_hypercharge_has_a_dflat_direction_with_only_the_sm_visible_algebra():
    frame = MIXED_DFLAT_FRAME
    support = mixed_dflat_support()
    assert hypercharge_level(MIXED_HYPERCHARGE) == Fraction(19, 9)
    oriented = [frame.orient(field.weight.visible) for field in support]
    for field in support:
        assert field.norm_squared > 0
        assert not any(field.weight.hidden)
        assert projected_wilson_weights(field.spatial, field.translation)[field.weight] >= 1
        assert standard_model_weight(field.weight, frame, MIXED_HYPERCHARGE) == (
            ((0, 0), (0,)), 0,
        )
    # The two components of the same (right, spectator) representation
    # occupy separate copies of that representation.
    group = CLASS_REPRESENTATIVES[1]
    highest = frame.restore(((0, 0), (0, 0), (1, 0), (1, 0)))
    assert projected_wilson_weights(group, 1)[WilsonWeight((0,) * 6, highest, 0, 0)] == 2

    moment = sp.Matrix([
        (left[1], *right, *spectator, field.weight.abelian)
        for (_, left, right, spectator), field in zip(oriented, support, strict=True)
    ])
    vev_norms = sp.Matrix([field.norm_squared for field in support])
    assert moment.T * vev_norms == sp.zeros(6, 1)
    assert moment.nullspace() == [sp.Matrix([[-1], [1], [2], [1], [1], [0]])]

    # Each triplet axis meets two of the three root pairs. Two distinct
    # axes in each factor ensure all their root generators are broken.
    assert {visible[2] for visible in oriented} >= {(-1, 0), (1, -1)}
    assert {visible[3] for visible in oriented} >= {(1, 0), (0, -1)}
    assert any(visible[1] == (0, -1) for visible in oriented)


def test_mixed_index_and_the_hypercharges_of_the_marked_yukawa():
    frame = MIXED_DFLAT_FRAME
    index = standard_model_chiral_index(frame, MIXED_HYPERCHARGE)
    assert tuple(index[multiplet] for multiplet in SM_FAMILY) == (8, 8, 6, 6, 8)
    multiplets = standard_model_multiplets(frame, MIXED_HYPERCHARGE)
    assert {weak for (_, weak), _ in multiplets} == {(0,), (1,)}
    doublets = sum(n * dim_a(2, colour) for ((colour, weak), _), n in multiplets.items()
                   if weak == (1,))
    assert doublets % 2 == 0

    spatial = CLASS_REPRESENTATIVES[-1]
    _, first, second = _shift(spatial, True)
    zero = (0,) * 8
    legs = (
        _weight(first, second, 1),
        _weight(zero, tuple(-x for x in second), 2),
        _weight(tuple(-x for x in first), zero, 3),
    )
    assert [standard_model_weight(w, frame, MIXED_HYPERCHARGE) for w in legs] == [
        (((0, 0), (0,)), sixths) for sixths in (-2, 2, 0)
    ]
