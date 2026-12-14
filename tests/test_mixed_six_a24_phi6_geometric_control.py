"""Exact coset and Gaussian certificates for the rank-two Z6 control."""
import unittest
from fractions import Fraction as F
from itertools import product

from sympy import Matrix, eye

# Basis n0,n1, where n1=-g n0 and N=A2(2).
G=Matrix([[4,-2],[-2,4]])
g=Matrix([[0,1],[-1,1]])
B=eye(2)-g**-2
period=(2*B).inv()


def norm(a,b):
    return a*a+b*b-a*b


def radius(a,b):
    return max(abs(a),abs(b),abs(a-b))


class TestA24Phi6GeometricControl(unittest.TestCase):
    def test_geometric_diagonal_and_crt(self):
        self.assertEqual(g.T*G*g,G)
        self.assertEqual(g**3,-eye(2))
        self.assertEqual((eye(2)-g).det(),1)  # unique P fixed point
        self.assertEqual(B.det(),3)
        self.assertEqual(period.T*G*period,G/12)
        # pL=m+w/2,pR=m-w/2: shifts w/2 are in N*, i.e. the
        # full lattice is exactly diagonal gluing in N*/N.
        self.assertTrue(all(x.q==1 for x in G/2))
        self.assertTrue(all(x.q==1 for x in G*B.inv()))
        Q=[Matrix([i,0]) for i in range(3)]
        A=[Matrix(t) for t in product(range(2),repeat=2)]
        cos={tuple(x%1 for x in B.inv()*q-a/2):(i,j)
             for (i,q),(j,a) in product(enumerate(Q),enumerate(A))}
        self.assertEqual(len(cos),12)
        # The six minimal period representatives are precisely one each
        # of the mixed nonzero Cartesian pairs.
        shortest={tuple(x%1 for x in period*Matrix([a,b]))
                  for a,b in product(range(-1,2),repeat=2) if norm(a,b)==1}
        self.assertEqual(len(shortest),6)
        self.assertEqual({cos[z] for z in shortest},set(product((1,2),(1,2,3))))

    def test_radius_shells_and_rational_gaussian_bound(self):
        # q=exp(-pi/sqrt(3)) < 1/6: show exp(9/5)>6, pi/sqrt(3)>9/5.
        self.assertGreater(sum(F(9,5)**k/F(factorial(k)) for k in range(8)),6)
        self.assertGreater(F(314,100)**2,3*F(9,5)**2)
        q=F(1,6)
        for r in range(1,12):
            values=sorted(norm(a,b) for a,b in product(range(-r,r+1),repeat=2)
                          if radius(a,b)==r)
            self.assertEqual(len(values),6*r)
            self.assertGreaterEqual(4*values[0],3*r*r)
            if r==1:
                self.assertEqual(values,[1]*6)
            if r==2:
                self.assertEqual(values,[3]*6+[4]*6)
        # At r>=3, ceil(3 r^2/4) >= 7 + 4*(r-3).
        # Six shortest coefficients sum to modulus one for both characters
        # nontrivial, regardless of the constant rephasing in that orbit.
        tail=6*q**3+6*q**4+6*q**7*(3-2*q**4)/(1-q**4)**2
        self.assertLess(q+tail,F(1,5))

    def test_affine_action_on_character_torsors(self):
        # A character torsor can be translated to a unique fixed origin:
        # g on geometric Z3 is inversion; on Z2^2 it permutes nonzeros.
        self.assertNotEqual((-1-1)%3,0)
        self.assertEqual((g-eye(2)).det()%2,1)
        self.assertEqual({tuple(x%2 for x in g**j*Matrix([1,0])) for j in range(3)},
                         {(1,0),(0,1),(1,1)})
        # A nontrivial character sums to -1 off the identity in both
        # factors, so the complete mix of nonzero labels sums to +1.
        for chi in ((1,-1,1,-1),(1,1,-1,-1),(1,-1,-1,1)):
            self.assertEqual(sum(chi[1:]),-1)


def factorial(n):
    p=1
    for j in range(2,n+1):
        p*=j
    return p
