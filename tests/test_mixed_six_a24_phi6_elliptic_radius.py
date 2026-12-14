"""One exact boost direction with a projected spin-two tower and FI support."""
import unittest
from collections import Counter

from sympy import Matrix, diag, eye, simplify, symbols
from sympy import Rational as R

from test_mixed_six_a24_one_cycle_discs import signvec
from test_mixed_six_a24_phi2_duality import frames
from test_mixed_six_a24_phi6_complement import atlas, cartan, coordinates, gram, projector
from test_mixed_six_a24_phi6_elliptic_fi import (
    SUPPORT,
    B,
    G,
    census,
    charge,
    chiral,
    marked_legs,
    untwisted,
)


def plane():
    _, _, _, W, A, *_ = frames()
    rho = W+A
    return -2*rho[:,0]-rho[:,1], signvec((1,2,0))


def boost(radius):
    c,s = plane()
    expanding = projector(Matrix.hstack(c,s))
    plus,minus = s+c,s-c
    # Null projectors are paired by (plus,minus)=-12, not normalized Euclideanly.
    return eye(32)-expanding-(plus*minus.T*G/radius+radius*minus*plus.T*G)/12


def orthogonal(p):
    return not any(Matrix.hstack(*plane()).T*G*Matrix(p))


class TestA24EllipticRadius(unittest.TestCase):
    def test_isotropic_line_and_mass_scaling(self):
        g,L,_,PL,PR,_ = chiral()
        c,s = plane()
        self.assertEqual(PL*c,c)
        self.assertEqual(PR*s,s)
        self.assertEqual(gram(Matrix.hstack(c,s)),diag(6,-6))
        plus,minus = s+c,s-c
        n = Matrix.hstack(plus,minus)
        self.assertEqual(gram(n),Matrix([[0,-12],[-12,0]]))
        a = coordinates(L,n)
        self.assertTrue(all(x.q==1 for x in a))
        self.assertEqual(g*n,-n)
        r=symbols('R',positive=True)
        M=boost(r)
        self.assertEqual((M.T*G*M-G).applyfunc(simplify),Matrix.zeros(32))
        self.assertEqual((g*M*L-M*g*L).applyfunc(simplify),Matrix.zeros(32,28))
        self.assertEqual((M*n-n*diag(1/r,r)).applyfunc(simplify),Matrix.zeros(32,2))
        self.assertEqual(simplify(gram(PR*M*plus)[0]),-6/r**2)
        self.assertEqual(simplify(gram(PL*M*plus)[0]),6/r**2)

    def test_at_most_one_rational_invariant_radius(self):
        g,L,_,Fix,P2,P3,PN = cartan(1)
        self.assertEqual(g*P2,-P2)
        self.assertEqual(gram(atlas(P2,L)).det(),48)
        # Entire right order-six plane is negative, fixed block positive.
        for P,sgn in ((Fix,1),(PN,-1)):
            self.assertTrue((sgn*gram(atlas(P,L))).is_positive_definite)
        # Exhibit a Q-basis of the order-three block where nullness is
        # 2 q(l)=q(r), q(x,y)=x^2-xy+y^2 (up to a common scale).
        inv = atlas(P3,L)
        g0,_,_,PL,PR,_=chiral()
        a=atlas(PL*P3,L)[:,0]
        b0=atlas(PR*P3,L)[:,0]
        b=(b0-g0*b0)/3
        q=Matrix([[2,-1],[-1,2]])
        self.assertEqual(gram(Matrix.hstack(a,g0*a,b,g0*b)),diag(2*q,-q))
        self.assertEqual(inv.cols,4)

    def test_generic_radius_preserves_all_projected_chiral_traces(self):
        g,*_=chiral()
        for k in (1,2,3):
            self.assertTrue(all(orthogonal(p) for p in census(k)))
        q=signvec((R(1,3),R(1,3),0))
        self.assertTrue(orthogonal(q))
        self.assertEqual(gram(q)[0],R(1,3))
        self.assertTrue(all(any(v==q0 and orthogonal(p)
                                for p,(v,_,_,_) in census(k).items())
                            for k,q0 in marked_legs()))
        self.assertTrue(all(any(v==q0 and orthogonal(p)
                                for p,(v,_,_,_) in census(1).items())
                            for q0 in SUPPORT))
        drop=[Matrix(p) for p in untwisted() if not orthogonal(p)]
        self.assertEqual(Counter(charge(p) for p in drop),
                         {(0,)*17+(6,):2,(0,)*17+(-6,):2})
        self.assertTrue(all(g*p!=p and g**2*p==p for p in drop))
        self.assertEqual({(B.T*G*p)[0] for p in drop},{-1,1})
