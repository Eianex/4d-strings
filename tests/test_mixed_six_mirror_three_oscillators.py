"""Exact Narain, rotation and three-cover residue checks for the third mode."""

import unittest
from fractions import Fraction as Q

from test_mixed_six_mirror_free_winding import P, dot, metric, z_rotation
from test_mixed_six_mirror_primitive_winding import LEFT
from test_mixed_six_mirror_winding_sewing import NS, OMEGA, OMEGA2, ONE, ZERO, V, mul, plus


class TestMirrorThreeOscillators(unittest.TestCase):
    def test_shifted_narain_point_and_self_projection(self):
        w=P
        Jw=(w[1],-w[0])
        beta=Q(-3,2)
        n=(0,1)
        self.assertEqual(tuple(a-beta*b for a,b in zip(n,Jw, strict=False)),metric(w))
        self.assertEqual(metric(w),(Q(1,2),0))
        self.assertEqual(dot(w,Jw),0)
        self.assertEqual(dot(w,metric(w)),dot(w,n))
        self.assertEqual(dot(w,n),Q(1,3))
        self.assertEqual(Q(2,9)+dot(LEFT[1],LEFT[1])/2+dot(w,n)+Q(1,3),1)
        self.assertEqual(Q(2,9)+dot(NS[1],NS[1])/2,Q(1,2))
        gauge_right=dot(LEFT[1],V[1])-dot(NS[1],V[1])
        mode=(-V[1][0])%1
        self.assertEqual((dot(n,w),gauge_right,mode),(Q(1,3),)*3)
        self.assertEqual(dot(n,w)+gauge_right+mode,1)

    def test_background_isometry_and_rotated_integer_momenta(self):
        # z_rotation is multiplication by omega in the Eisenstein basis.
        w=P
        for n in range(-9,10):
            beta=Q(-3,2)*n
            can=tuple(a+beta*b for a,b in zip(metric(w),(w[1],-w[0]), strict=False))
            self.assertEqual(can,(Q(1-n,2),n))
            self.assertEqual(all(x.denominator==1 for x in can),n%2==1)
        for _ in range(3):
            w=z_rotation(w)
            Jw=(w[1],-w[0])
            self.assertEqual(dot(w,metric(w)),Q(1,3))
            self.assertEqual(dot(w,Jw),0)
            n=tuple(a-Q(3,2)*b for a,b in zip(metric(w),Jw, strict=False))
            self.assertTrue(all(x.denominator==1 for x in n))
            self.assertEqual(dot(w,n),Q(1,3))
        self.assertEqual(w,P)

    def test_lifted_residues_cancel_but_the_oscillator_does_not(self):
        # Work in the Eisenstein ring; omit a common nonzero b * conjugate(p_L).
        u=(ONE,OMEGA,OMEGA2)
        pbar=(ONE,OMEGA2,OMEGA)
        self.assertEqual(plus(plus(*pbar[:2]),pbar[2]),ZERO)
        self.assertEqual(tuple(mul(a,b) for a,b in zip(u,pbar, strict=False)),(ONE,)*3)
        self.assertEqual(plus(plus(ONE,ONE),ONE),(3,0))
        self.assertEqual(sum((Q(1,6),Q(1,3),Q(1,2))),1)
