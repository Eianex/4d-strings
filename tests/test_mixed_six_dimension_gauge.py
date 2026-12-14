from collections import Counter
from fractions import Fraction as Q

from sympy import Rational

from strings4d.mixed_six_dimension_controls import leech_dimension_control
from strings4d.mixed_six_dimension_gauge import (
    half_turn_oscillator_ranks,
    neutral_half_turn_control,
    pure_left_dual_shell,
)


def test_half_turn_has_eight_currents_before_order_three_and_four_after():
    for dim, sig in ((5, (5, 1)), (6, (4, 4))):
        assert neutral_half_turn_control(dim) == (Q(1, 2), sig, {0: 10, Q(1, 2): 6})
        assert half_turn_oscillator_ranks(dim) == (8, 4)
        (vacuum,) = pure_left_dual_shell(dim, 3, 1)
        assert not any(vacuum[0]) and vacuum[1] == 0


def test_five_dimensional_order_three_hypermultiplets_have_nonzero_old_charge():
    gram, g = leech_dimension_control(5)
    reps = pure_left_dual_shell(5, 2, Rational(2, 3))
    assert Counter(n for _, n in reps) == {0: 1, Rational(2, 3): 24}
    match = {tuple(p) for p, n in pure_left_dual_shell(5, 1, Rational(1, 3)) if n}
    assert len(match) == 12
    fixed_charges = set()
    for p, n in reps:
        if not n:
            continue
        plus, minus = (p + p * g) / 2, (p - p * g) / 2
        assert plus * g == plus and minus * g == -minus
        assert (plus * gram * plus.T)[0] == (minus * gram * minus.T)[0] == Rational(1, 3)
        fixed_charges.add(tuple(plus))
    assert fixed_charges == match


def test_order_three_massless_ramond_polarization_in_5d():
    q = (Q(1, 2), Q(-1, 2), Q(-1, 2), Q(1, 2))
    v = (0, 0, Q(1, 3), Q(-1, 3))
    r = tuple(a + 2 * b for a, b in zip(q, v, strict=True))
    assert sum(q) % 2 == 0
    assert sum(z * z for z in r) == 1 - 2 * Q(1, 3) * Q(2, 3)
