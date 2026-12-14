from fractions import Fraction

import pytest
from sympy import Matrix, zeros

from strings4d.mixed_six_modular import (
    LEFT,
    RIGHT,
    oscillator_data,
    stabilizer_certificate,
    transformed_period,
    untwisted_seed_period,
)


@pytest.mark.parametrize(("level","certificate"),[(2,(3,5,2)),(3,(8,4,2)),(6,(24,9,3))])
def test_schreier_certificate(level,certificate):
    assert stabilizer_certificate(level) == certificate


def test_frame_energies_and_periods():
    assert all(untwisted_seed_period(d) for d in (1,2,3))
    assert tuple(oscillator_data(LEFT[d],1)[0] for d in (1,2,3)) == (
        Fraction(-1,12),Fraction(-1,4),Fraction(-5,12))
    assert tuple(oscillator_data(RIGHT[d],1)[0] for d in (1,2,3)) == (
        Fraction(1,18),Fraction(-1,36),0)
    assert oscillator_data(LEFT[1],3)[0] == Fraction(-5,12)
    assert oscillator_data(RIGHT[1],3)[0] == 0


def test_dual_period_must_include_quadratic_form_not_just_exponent():
    # U gives an even dual; <2> has discriminant exponent 2 but level 4.
    u = Matrix([[0,1],[1,0]])
    assert all(transformed_period(d,u,zeros(1,2)) for d in (1,2,3))
    assert transformed_period(1,u,zeros(1,2),primitive_cusp=True)
    assert not transformed_period(1,Matrix([[2]]),zeros(1,1),primitive_cusp=True)
