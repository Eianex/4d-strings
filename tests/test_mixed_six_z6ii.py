"""Finite charge checks for the mixed cubic on the tilted Leech plane."""

from fractions import Fraction
from itertools import product

from strings4d.mixed_six_z6ii import (
    charged_one,
    charged_three,
    neutral_pair_histogram,
    right_ground_charges,
    right_yukawa_triples,
    symmetric_block_norm,
)


def test_right_rns_all_three_assignments():
    for k in (1,2,3):
        ns, ramond = (right_ground_charges(k,s) for s in ("NS","R"))
        assert len(ns) == (1,2,2)[k-1] and {h for _,h in ns} == {Fraction(1,2)}
        assert len(ramond) == (2,4,4)[k-1] and {h for _,h in ramond} == {Fraction(5,8)}
        neutral = right_yukawa_triples(k)
        assert len(neutral) == 2
        assert all(triple[k-1][0:2] == (0,0) for triple in neutral)
        assert {(triple[k-1][2:]) for triple in neutral} == {((1,2,3),(2,4,0),(3,0,3))[k-1]}


def test_shells_and_gauge_obstruction():
    # The metric on each block is >= (2/3)(x²+y²), which bounds these searches.
    g3_block = tuple((Fraction(i,2),Fraction(j,2)) for i,j in product(range(-3,4),repeat=2)
                     if (i-j)%3 == 0 and symmetric_block_norm(
                         (Fraction(i,2),Fraction(j,2),0,0,0,0)) == 1)
    assert len(g3_block) == 6
    assert {p[:2] for p in charged_three() if any(p[:2])} == set(g3_block)
    for s in (-1,1):
        block = tuple((Fraction(i,2)+Fraction(s,6),Fraction(j,2)+Fraction(s,6))
                      for i,j in product(range(-2,3),repeat=2))
        cost = [symmetric_block_norm((*p,0,0,0,0)) for p in block]
        assert min(cost) == Fraction(1,9) and cost.count(Fraction(1,9)) == 3
        block = tuple((i+Fraction(s,3),j+Fraction(s,3))
                      for i,j in product(range(-2,3),repeat=2))
        assert min(symmetric_block_norm((*p,0,0,0,0)) for p in block) == Fraction(4,9)
    for signs in product((-1,1), repeat=3):
        assert len(charged_one(signs)) == 27
        assert {symmetric_block_norm(p) for p in charged_one(signs)} == {Fraction(1,3)}
        histogram, accepted = neutral_pair_histogram(signs)
        assert histogram == {Fraction(2,3):81,Fraction(1):162,Fraction(5,3):162,Fraction(2):81}
        assert not accepted
