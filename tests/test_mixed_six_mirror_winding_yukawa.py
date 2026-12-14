"""Exact certificates for the unique compact lift of the winding block."""

import unittest
from fractions import Fraction as Q
from itertools import product

from test_mixed_six_mirror_winding_sewing import OMEGA, OMEGA2, ONE, ZERO, P, mul, neg, plus


def sub(a,b):
    return plus(a,neg(b))


def scale(a,c):
    return tuple(c*x for x in a)


def compose(g,h):
    L,v=g
    M,w=h
    return (mul(L,M),plus(v,mul(L,w)))


class TestMirrorWindingYukawa(unittest.TestCase):
    def test_signed_affine_monodromies_and_unique_relative_lift(self):
        rotate=(OMEGA,neg(ONE))
        inverse_rotate=(OMEGA2,neg(P))
        winding=(ONE,P)
        self.assertEqual(mul(sub(OMEGA,ONE),P),neg(ONE))
        self.assertEqual(compose(compose(rotate,inverse_rotate),winding),(ONE,ZERO))
        K=sub(ONE,OMEGA)
        J=sub(ONE,OMEGA2)
        for a,b,c,d in product(range(-2,3),repeat=4):
            x,y=(a,b),(c,d)
            g=(OMEGA,plus(rotate[1],mul(K,x)))
            h=(OMEGA2,plus(inverse_rotate[1],mul(J,y)))
            self.assertEqual(compose(compose(g,h),winding)[1],mul(K,sub(x,y)))
            self.assertEqual(compose(compose(g,h),winding)==(ONE,ZERO),x==y)

    def test_rotated_sources_and_harmonic_endpoint(self):
        windings=[P,mul(OMEGA,P),mul(OMEGA2,P)]
        self.assertEqual(plus(plus(*windings[:2]),windings[2]),ZERO)
        self.assertEqual([mul(OMEGA,w) for w in windings],windings[1:]+windings[:1])
        jump=plus(plus(scale(windings[0],Q(1,2)),
                       scale(windings[1],Q(1,6))),scale(windings[2],Q(-1,6)))
        start=neg(P)
        end=plus(start,jump)
        self.assertEqual(jump,mul(P,P))
        self.assertEqual(mul(sub(ONE,OMEGA),start),neg(ONE))
        self.assertEqual(mul(sub(ONE,OMEGA2),end),neg(P))
        self.assertEqual(Q(1,2)/(Q(1,2)-1),-1)  # t=u^3/(u^3-1)
