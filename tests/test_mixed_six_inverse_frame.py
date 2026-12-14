"""Exhaustive exact checks, allowing signed frame shapes."""

from fractions import Fraction as Q
from math import gcd

from strings4d.mixed_six_inverse_frame import Spectrum, spectra

LEECH = Spectrum(8, 4, 4, 2)


def test_two_independent_vacuum_formulas_agree():
    for s in spectra():
        vals = tuple(
            sum(Q(m * gcd(d, k) ** 2, 24 * d) for m, d in zip(s.frame, (1, 2, 3, 6), strict=True))
            for k in (1, 2, 3)
        )
        assert s.deficits == vals


def test_additive_relation_and_half_turn_select_the_frame_even_if_signed():
    add = [s for s in spectra() if sum(s.deficits[:2]) == s.deficits[2]]
    assert len(add) == 21
    assert {s.six for s in add} == {2, 6, 10}
    assert [s for s in add if s.deficits[2] == Q(1, 2)] == [LEECH]
    nontrivial = [s for s in add if s.deficits[0] > 0 and s.deficits[1] > 0]
    assert len(nontrivial) == 7
    assert {s.deficits[1] for s in nontrivial} == {Q(1, 3)}
    assert [s for s in nontrivial if (6 * s.deficits[0]).denominator == 1] == [LEECH]


def test_two_endpoint_deficits_have_three_solutions_but_only_one_with_both_modes():
    both = [s for s in spectra() if s.deficits[::2] == (Q(1, 6), Q(1, 2))]
    assert set(both) == {Spectrum(10, 8, 3, 0), LEECH, Spectrum(6, 0, 5, 4)}
    assert [s for s in both if s.two and s.six] == [LEECH]
    assert LEECH.frame == (2, 2, 2, 2)
    assert LEECH.deficits == (Q(1, 6), Q(1, 3), Q(1, 2))
