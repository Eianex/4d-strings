"""Exact momentum and orbit tests for the neutral mixed channel."""

from collections import Counter
from fractions import Fraction
from itertools import product

from sympy import Matrix, eye

from strings4d.mixed_six_neutral import (
    GRAM3,
    SHIFT3,
    oscillator_multiplicities,
    projection,
    pure_left_action,
    shifted_shell,
)
from strings4d.mixed_six_z6ii import charged_one, symmetric_block_norm


def test_all_eight_neutral_fibres_and_momentum_orbits():
    g = pure_left_action()
    gram = Matrix(GRAM3)/3
    assert all(x.q == 1 for x in g)
    assert g**2 == eye(10) and g*gram*g.T == gram
    for signs in product((-1,1),repeat=3):
        center = tuple(Fraction(x,3) for x in SHIFT3[signs])
        assert all((2*x-Fraction(2*signs[i//2],3))%1 == 0
                   for i,x in enumerate(projection(center)))
        vectors = {p for p,n in shifted_shell(signs) if n==Fraction(2,3)}
        assert len(vectors) == len(shifted_shell(signs)) == 12
        pairs = Counter(projection(p) for p in vectors)
        assert Counter(pairs.get(tuple(-x for x in q),0) for q in charged_one(signs)) == {0:21,2:6}
        for p in vectors:
            assert symmetric_block_norm(projection(p)) == Fraction(1,3)
            reflected = tuple(Fraction(x) for x in Matrix([p])*g)
            assert reflected != p and reflected in vectors
            assert projection(reflected) == projection(p)


def test_order_two_massless_oscillator_can_cancel_any_odd_ground_phase():
    osc = oscillator_multiplicities()
    assert osc == {1:2,3:4,5:2}
    for phase in (1,3,5):
        assert osc[-phase%6] >= 2
