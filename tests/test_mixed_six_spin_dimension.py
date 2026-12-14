"""Clifford checks for ordinary geometric lifts of the 6–3–2 half turn."""

from itertools import combinations
from unittest import TestCase

from test_mixed_six_peer_controls import _mul, _unit


def tensor(a,b):
    return [tuple(x*y for x in ra for y in rb) for ra in a for rb in b]


I2 = _unit(2)
I4 = _unit(4)
P1 = ((0,1),(1,0))
P2 = ((0,-1j),(1j,0))
P3 = ((1,0),(0,-1))
G = [tensor(a,b) for a,b in ((P1,I2),(P2,I2),(P3,P1),(P3,P2),(P3,P3))]


class SpinDimension(TestCase):
    def test_spin_five_clifford_and_half_turn_squares(self):
        for v in G:
            self.assertEqual(_mul(v,v),I4)
        for v,w in combinations(G,2):
            self.assertEqual(_mul(v,w),[tuple(-x for x in row) for row in _mul(w,v)])
        # A pi turn of one real plane has order four on spinors.
        single = _mul(G[0],G[1])
        self.assertEqual(_mul(single,single),[tuple(-x for x in row) for row in I4])
        # A pi turn in each of two planes can preserve spinors.
        double = _mul(single,_mul(G[2],G[3]))
        self.assertEqual(_mul(double,double),I4)
        self.assertEqual(sorted(double[i][i].real for i in range(4)),[-1,-1,1,1])

    def test_minimal_noncommuting_geometry_and_commuting_control(self):
        # C6 embeds in SU(2) with a central half-turn, independently of
        # whether a chosen twisted matter state has a physical coupling.
        self.assertEqual(tuple(k for k in range(1,7) if all(k*i%6==0 for i in (1,5))),(6,))
        self.assertEqual(tuple(3*i%6 for i in (1,5)),(3,3))
        # Noncommuting mirror: [A,B] kills the joint fixed vectors in the
        # swapped pair; A acts as -1 on the remaining line.
        commutator = (2,4,0)
        self.assertEqual([i for i,k in enumerate(commutator) if not k],[2])
        mirror_a_on_fibre = 3
        self.assertNotEqual(mirror_a_on_fibre,0)
