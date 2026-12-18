from collections import Counter
from fractions import Fraction

import sympy as sp

from strings4d.opus_b_trinification import k_y, level_coefficients, spectrum_27


def test_r5012_hypercharge_coefficients_and_27():
    assert level_coefficients() == (Fraction(1, 3), Fraction(1), Fraction(1, 3))
    states = spectrum_27()
    assert len(states) == 27
    by_block = {}
    for block, y, t3 in states:
        by_block.setdefault(block, []).append((y, t3))
    # quarks: per colour Q (two states Y = 1/6) and an exotic D (Y = -1/3)
    assert Counter(y for y, _ in by_block["(3,3b,1)"]) == Counter(
        {sp.Rational(1, 6): 6, sp.Rational(-1, 3): 3}
    )
    # antiquarks: u^c (-2/3), d^c and D^c (1/3)
    assert Counter(y for y, _ in by_block["(3b,1,3)"]) == Counter(
        {sp.Rational(-2, 3): 3, sp.Rational(1, 3): 6}
    )
    # leptons: L and H_d (Y = -1/2), H_u (Y = 1/2), e^c (Y = 1), nu^c and S (Y = 0); Q = T3_L + Y
    half = sp.Rational(1, 2)
    pairs = Counter((sp.nsimplify(y + t3), y) for y, t3 in by_block["(1,3,3b)"])
    assert pairs == Counter(
        {(0, -half): 2, (-1, -half): 2, (0, 0): 2, (1, half): 1, (0, half): 1, (1, 1): 1}
    )


def test_r5012_five_thirds_iff_equal_levels():
    for k in (1, 2, 3, 6):
        assert k_y(Fraction(k), Fraction(k)) / k == Fraction(5, 3)
    for kl, kr in [(1, 2), (2, 1), (3, 6), (6, 3), (6, 2)]:
        assert k_y(Fraction(kl), Fraction(kr)) / kl != Fraction(5, 3)
    assert k_y(Fraction(6), Fraction(6)) == 10
