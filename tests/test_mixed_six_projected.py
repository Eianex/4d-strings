from fractions import Fraction as F

from strings4d.mixed_six_projected import origin_exponent


def test_reference_triple_bare_phases_and_half_oscillator():
    g, v = F(49, 18), F(7, 18)
    gauge = (F(1, 18), F(1, 9), F(5, 6))
    right = (F(8, 9), F(5, 18), F(5, 6))
    bare = [
        origin_exponent(k, a, b, g, v) for k, (a, b) in enumerate(zip(gauge, right, strict=True), 1)
    ]
    assert bare == [0, F(1, 2), F(1, 2)]
    assert sum(bare) % 1 == 0
    assert origin_exponent(3, gauge[2], right[2], g, v, oscillator=F(1, 2)) == 0
    assert origin_exponent(3, gauge[2] + F(1, 3), right[2], g, v) == F(5, 6)
