"""Exact affine product, charges and covering weights of the winding channel."""

import unittest
from fractions import Fraction as Q

from test_mixed_six_mirror_free_winding import dot

V = ((Q(1,6), Q(-1,3), Q(1,6)), (Q(-1,3),0,Q(1,3)), (0,Q(1,2),Q(-1,2)))
GAUGE = (tuple(-u for u in V[0]), V[1], (Q(1,3),Q(-1,6),Q(-1,6)))
NS = tuple(tuple(a+b for a,b in zip(v,q, strict=False))
           for v,q in zip(V,((0,1,0),(1,0,0),(0,0,1)), strict=False))
H = (1,1,-2)
ONE, OMEGA, OMEGA2, P, ZERO = (Q(1),0),(0,Q(1)),(-1,-1),(Q(2,3),Q(1,3)),(0,0)


def plus(a,b):
    return tuple(x+y for x,y in zip(a,b, strict=False))


def neg(a):
    return tuple(-x for x in a)


def mul(a,b):
    x,y = a
    z,w = b
    return (x*z-y*w,x*w+y*z-y*w)


def B(x):
    a,b,c=x
    return (plus(mul(OMEGA2,a),neg(P)),plus(b,P),mul(OMEGA,c))


def A(x):
    a,b,c=x
    return (b,a,plus(neg(c),ONE))


def r(x):
    a,b,c=x
    return (plus(b,neg(P)),mul(OMEGA,plus(a,P)),plus(neg(mul(OMEGA2,c)),ONE))


class TestMirrorWindingSewing(unittest.TestCase):
    def test_exact_affine_product_and_compatible_localizations(self):
        for x in ((ZERO,)*3,(ONE,ZERO,ZERO),(ZERO,ONE,ZERO),(ZERO,ZERO,ONE)):
            self.assertEqual(r(B(A(x))),x)
        fixed_r = (neg(P),ZERO,neg(OMEGA2))
        fixed_a = (ZERO,ZERO,(Q(1,2),0))
        self.assertEqual(r(fixed_r),fixed_r)
        self.assertEqual(A(fixed_a),fixed_a)
        self.assertNotEqual(mul(OMEGA,fixed_a[2]),fixed_a[2])
        self.assertEqual(B((ZERO,)*3)[1],P)
        # r's third eigenvalue is -omega^2 = zeta_6, not omega^2.
        self.assertEqual(mul(neg(OMEGA2),neg(OMEGA2)),OMEGA)
        self.assertEqual(mul(neg(OMEGA2),OMEGA),neg(ONE))

    def test_levels_e8_glue_and_invariant_gauge_current(self):
        bare = tuple(tuple(a-b for a,b in zip(p,v, strict=False)) for p,v in zip(GAUGE,V, strict=False))  # noqa: E501
        self.assertEqual(bare[0],(Q(-1,3),Q(2,3),Q(-1,3)))
        self.assertEqual(bare[1],(0,0,0))
        self.assertEqual(bare[2],neg(bare[0]))
        P_E8 = (0,1,0,1,0,0,0,0)
        self.assertEqual(sum(P_E8)%2,0)
        self.assertEqual(dot(P_E8,P_E8)-dot(bare[0],bare[0]),Q(4,3))
        self.assertEqual(tuple(dot(p,H) for p in GAUGE),(Q(1,2),-1,Q(1,2)))
        self.assertEqual(tuple(sum(p) for p in GAUGE),(0,0,0))
        delta=(Q(1,4),Q(2,9),Q(1,4))
        for i in range(3):
            fractions = [x % 1 for x in V[i]]
            self.assertEqual(sum(a*(1-a) for a in fractions)/2,delta[i])
            self.assertEqual(delta[i]+dot(NS[i],NS[i])/2,Q(1,2))
            self.assertEqual(delta[i]+dot(GAUGE[i],GAUGE[i])/2+Q(2,3),1)
        self.assertEqual(tuple(dot(p,v)-dot(q,v) for p,q,v in zip(GAUGE,NS,V, strict=False)),
                         (0,Q(1,3),0))

    def test_cover_charge_neutrality_and_primary_weight(self):
        ramond = tuple(tuple(q-Q(1,2) for q in NS[i]) if i != 1 else NS[i]
                       for i in range(3))
        expected = ((Q(1,6),Q(-1,3),0,Q(1,6)),(Q(-1,6),Q(2,3),0,Q(-1,2)))
        for row,charges in zip((GAUGE,ramond),expected, strict=False):
            r,b,a=row
            self.assertEqual((sum(r[:2]),b[0],b[1],sum(a[:2])),charges)
            self.assertEqual(sum(charges),0)
            self.assertEqual(sum(p[2] for p in row),0)
            for x,y,_ in (r,a):
                self.assertEqual(abs(x-y),Q(1,2))
                self.assertEqual((x*x+y*y)/2,Q(1,16)+(x+y)**2/4)
