"""Check triality module selection, compact helicity filter, and finite weights."""

from fractions import Fraction as Q
from itertools import product

from strings4d.mixed_six_rotation_triality import (
    a2_level_three_weight,
    compact_twining_leading,
    conjugate_fundamental_fusion,
    half_root_bottom,
    projected_half_current,
    simple_current,
)


def test_half_root_flow_matches_oscillator_counts():
    fund = (1, 0)
    primitive = simple_current(fund)
    excited = simple_current(primitive)
    assert (primitive, excited, simple_current(excited)) == ((2, 1), (0, 2), fund)
    assert [a2_level_three_weight(x) for x in (fund, primitive, excited)] == [
        Q(2, 9),
        Q(8, 9),
        Q(5, 9),
    ]
    assert [half_root_bottom(x) for x in (primitive, excited, fund)] == [
        (Q(5, 36), 1, 1),
        (Q(11, 36), 2, -2),
        (Q(17, 36), 3, 1),
    ]
    assert {half_root_bottom(w) for w in ((3, 0), (0, 3))} == {
        (Q(1, 4), 1, 3),
        (Q(1, 4), 1, -3),
    }
    assert half_root_bottom((0, 0)) == (Q(3, 4), 4, 0)
    assert half_root_bottom((1, 1)) == (Q(1, 4), 2, 0)


def test_projection_and_fusion_only_allow_crossed_oscillators():
    # The full NS C² phases are 0,1/3. J takes the 15 into the excited 6-bar.
    j = projected_half_current((Q(0), Q(1, 3)), Q(2, 3))
    assert j == 1
    powers = {0: (0, 0), 1: (3, 0), 2: (0, 3)}
    allowed = []
    for d4_on_primitive, d4_on_half in product((False, True), repeat=2):
        p = (0, 2) if d4_on_primitive else (2, 1)
        w = powers[(j + d4_on_half) % 3]
        if w[::-1] in conjugate_fundamental_fusion(p):
            allowed.append((d4_on_primitive, d4_on_half))
    assert allowed == [(False, True), (True, False)]
    assert conjugate_fundamental_fusion((2, 1)) == ((3, 0), (1, 1))
    assert conjugate_fundamental_fusion((0, 2)) == ((0, 3), (1, 1))


def test_compact_trace_and_middle_helicity():
    assert compact_twining_leading(3) == (Q(-1, 24), 1)
    assert compact_twining_leading(4) == (Q(1, 18), 3)
    # Product tr(C³)=tr_K(C³)*tr_D4(h)*s_other, where tr_D4(h)=-1.
    # Both mixed channels require the middle Y=-1 doublet, h=-1.
    for total, survives in ((3, True), (-3, False)):
        s_other = total // -3
        assert (s_other * (-1) == 1) == survives
