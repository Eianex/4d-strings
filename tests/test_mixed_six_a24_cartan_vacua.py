"""Partial stress energies in every invariant Weyl Cartan of this A24 shift."""
import unittest
from collections import Counter
from fractions import Fraction as F
from itertools import product

from test_mixed_six_a24_colour_shell import BLOCKS, PAIRS, B
from test_mixed_six_a24_toral_yukawa import sectors


def relative_weight(v):
    """The SU(n)_1 stress energy on an all-exponential weight."""
    n=len(v)
    return (sum(x*x for x in v)-F(sum(v)**2,n))/7200


def twist_weight(n):
    return (n-F(1,n))/24


def possible_cycle_selections(n):
    step=6//n
    for i in range(step):
        yield from product(*(BLOCKS[j] for j in range(i,6,step)))


class TestA24CartanVacua(unittest.TestCase):
    def test_all_monomial_cycle_subsets_and_vacuum_energies(self):
        primitive=[p for p,v in sectors()[1].items() if v]
        self.assertEqual(len(primitive),64)
        self.assertEqual(list(map(len,BLOCKS)),[4,3,3,3,3,3])
        stats={}
        for n in (2,3,6):
            choices=tuple(possible_cycle_selections(n))
            counts=Counter()
            for p,cycle in product(primitive,choices):
                v=tuple(p[i] for i in cycle)
                step=60//n
                self.assertEqual(len({x%60 for x in v}),n)
                self.assertEqual(len({x%step for x in v}),1)
                counts[max(v)-min(v),relative_weight(v)]+=1
            self.assertEqual(counts,{(60-60//n,twist_weight(n)):64*len(choices)})
            stats[n]=len(choices)
        self.assertEqual(stats,{2:30,3:63,6:972})

    def test_extra_three_a1_factors_are_vacua_for_any_swap(self):
        primitive=[p for p,v in sectors()[1].items() if v]
        self.assertEqual([abs(B[i]-B[j])%6 for i,j in PAIRS],[3,3,3])
        for p,(i,j) in product(primitive,PAIRS):
            self.assertEqual(abs(p[i]-p[j]),30)
            self.assertEqual(relative_weight((p[i],p[j])),F(1,16))


if __name__=="__main__":
    unittest.main()
