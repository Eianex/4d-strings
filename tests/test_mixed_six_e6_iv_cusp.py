"""Full invariant Narain cusp and protected three-point subspace for IV h=0."""

from collections import Counter
from unittest import TestCase

from test_mixed_six_e6_central_three_cusp import W0, W3, gram
from test_mixed_six_e6_central_three_cusp_yukawa import powmat, sub
from test_mixed_six_e6_iv_full_shift import (
    L_LEFT,
    L_RIGHT,
    R_ENERGY72,
    H,
    bosonic_triples,
    energy72,
    phase,
)
from test_mixed_six_e6_iv_right_glue import D4_NODES, W
from test_mixed_six_peer_controls import E6, Q, _apply, _diag, _dot, _mul, _rank, _unit

A2 = ((2,-1),(-1,2))
A2_ACTION = ((0,1),(-1,-1))
U = [tuple(W0[i][j] for j in D4_NODES) for i in D4_NODES]
GL = tuple(tuple(E6[i][j] for j in D4_NODES) for i in D4_NODES)
T = ((1,0,1,0),(0,1,-1,0),(0,-1,0,-1),(0,-1,0,1))
LEFT_A2 = (_unit(6)[0],_apply(_unit(6)[0],W3))
WITNESS = (
    (((1,-5,1,1),(0,)*6,(-5,-3,1,1,1,1),(-4,-4,2,0,2,2)),
     ((2,-4,2,2),(0,)*6,(2,6,2,-4,2,-4),(4,4,-2,0,-2,-2)),
     ((-3,9,-3,-3),(0,)*6,(3,-3,-3,3,-3,3),(0,)*6)),
    (((-4,2),(1,1,1,1)),((4,-2),(2,-4,2,2)),((0,0),(-3,3,-3,-3))),
)


class E6IVCusp(TestCase):
    def test_exact_isometric_intertwiner_on_all_six_right_directions(self):
        # Four roots in the left D4 and two in the last left E6
        # are paired with roots in the right D4 and A2.
        self.assertEqual(_mul(U,T),_mul(T,W))
        self.assertEqual(gram(T,T,_unit(4)),list(map(list,GL)))
        self.assertTrue(all(sum(row)%2 == 0 for row in T))
        self.assertEqual(_rank(T),4)
        self.assertEqual(gram(LEFT_A2,LEFT_A2,E6),list(map(list,A2)))
        self.assertEqual(_mul(LEFT_A2,W3),_mul(A2_ACTION,LEFT_A2))
        matched = _diag(GL,A2)
        actual = _diag(GL,A2,GL,A2)
        actual[6:] = [tuple(-x for x in row) for row in actual[6:]]
        eye = _unit(6)
        plus = [x+x for x in eye]
        minus = [x+tuple(-a for a in x) for x in eye]
        self.assertEqual(gram(plus,plus,actual),[[0]*6 for _ in eye])
        self.assertEqual(gram(plus,minus,actual),[[2*x for x in row] for row in matched])
        # These powers fix respectively no, two and two active directions
        # per chirality. Only D4 for k=2, only A2 for k=3.
        self.assertEqual([_rank(sub(powmat(W,k),_unit(4))) for k in (1,2,3)],[4,2,4])
        self.assertEqual([_rank(sub(powmat(A2_ACTION,k),_unit(2))) for k in (1,2,3)],[2,2,0])
        x = T[0]
        self.assertEqual(len({_apply(x,powmat(W,k)) for k in range(6)}),6)

    def test_selected_cubic_saturates_the_blocks_with_fixed_momenta(self):
        triples = list(bosonic_triples())
        self.assertIn(WITNESS,triples)
        floors = Counter((energy72(l[1][0],L_LEFT[0]),energy72(l[2][3],L_LEFT[3]))
                         for l,r in triples)  # noqa: E741
        self.assertEqual(floors,{(8,0):288,(32,0):144})
        left,right = WITNESS
        self.assertEqual(energy72(left[1][0],L_LEFT[0]),8)
        self.assertEqual(energy72(left[2][3],L_LEFT[3]),0)
        for k,(l,r,h,w) in enumerate(zip(left,right,H,(Q(3,8),Q(3,8),Q(1,2)), strict=False),1):  # noqa: E741
            self.assertEqual(phase(k,l,r),0)
            self.assertEqual(sum(energy72(z,d) for z,d in zip(l,L_LEFT, strict=False)),72)
            self.assertEqual(tuple(energy72(z,d) for z,d in zip(r,L_RIGHT, strict=False)),
                             tuple(e[k-1] for e in R_ENERGY72))
            self.assertEqual(sum(e[k-1] for e in R_ENERGY72)/Q(72)+_dot(h,h)/2,w)
