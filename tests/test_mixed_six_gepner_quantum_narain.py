"""Quantum generator of the c=3 Fermat parent, from gluing to Narain."""
import unittest
from fractions import Fraction
from itertools import product

from sympy import I, Matrix, diag, eye, simplify, sqrt, symbols


def coordinates(r,s):
    return Matrix([r,s-r,-s])


def phi(x,y):
    # Twist coefficient of J; D has zero first entry.
    return (x[0]-y[0])%3


M=Matrix([[0,0,0,1],[0,0,-1,0],[0,1,-1,0],[-1,0,0,-1]])


class TestQuantumNarain(unittest.TestCase):
    def test_exact_even_complements_and_common_enhancement(self):
        K=Matrix([[2,-1],[-1,2]])
        gram=diag(K,-K)/3
        for sign in (-1,1):
            B=Matrix([[3,-1,-sign,-sign],[0,1,0,0],[0,0,1,0],[0,0,0,1]])
            even=B.T*gram*B
            self.assertTrue(all(x.is_integer for x in even))
            self.assertTrue(all(x%2==0 for x in even.diagonal()))
            self.assertEqual(even.det(),1)
        roots=set()
        for r,s in product(range(-3,4),repeat=2):
            x=coordinates(r,s)
            if (r+s)%3==0 and x.dot(x)==6:
                roots.add(tuple(x))
        self.assertEqual(roots,{tuple(a*(3*(i==j)-1) for i in range(3))
                               for j in range(3) for a in (-1,1)})

    def test_fermion_supercurrent_and_cartan_rotations(self):
        J=Matrix([1,1,1])
        Z=Matrix([0,0,0])
        self.assertEqual((phi(J,Z),phi(Z,J)),(1,2))
        for i in range(3):
            x=3*eye(3)[:,i]
            self.assertEqual((phi(x,Z),phi(Z,x)),(0,0))
            r=x-J
            self.assertEqual((phi(r,Z),phi(Z,r)),(2,1))
            self.assertEqual(r.dot(r),6)
        S=Matrix([[0,1,0],[0,0,1],[1,0,0]])
        self.assertEqual(S**3,eye(3))
        self.assertEqual(S*S.T,eye(3))
        z=(-1+I*sqrt(3))/2
        D=diag(1,z,z**2)
        self.assertTrue(all(simplify(x)==0 for x in D*S*D.inv()-z**2*S))
        self.assertTrue(all(simplify(x)==0 for x in D.conjugate()*S*D.conjugate().inv()-z*S))

    def test_integral_momentum_and_winding_map(self):
        form=Matrix([[0,0,1,0],[0,0,0,1],[1,0,0,0],[0,1,0,0]])
        self.assertEqual(M.T*form*M,form)
        self.assertEqual(M**3,eye(4))
        self.assertEqual((eye(4)-M).det(),9)
        m1,m2,n1,n2,t=symbols("m1 m2 n1 n2 t")
        x=Matrix([m1,m2,n1,n2])
        y=M*x
        a,b=m2-t*m1,n1+t*n2
        ap,bp=y[1]-t*y[0],y[2]+t*y[3]
        self.assertEqual(simplify(ap+b),0)
        self.assertEqual(simplify(bp-a+b),0)
        rho=symbols("rho")
        self.assertEqual(simplify(ap-bp/(rho+1)-(a+rho*b)/(rho+1)*(-1)),0)
        for z in ((-1+I*sqrt(3))/2,(-1-I*sqrt(3))/2):
            self.assertEqual(simplify(ap+z*bp-z*(a+z*b)),0)

    def test_complex_twist_vacuum_and_marginal(self):
        v=Fraction(1,3)
        self.assertEqual(v*(1-v)/2+v*v/2,Fraction(1,6))
        # Hesse primary has psi_L psi_R phase zero; replacing both by
        # their superdescendants reverses charges, again zero.
        self.assertEqual((1-1)%3,0)
        self.assertEqual((-1+1)%3,0)
        self.assertNotEqual((-1-1)%3,0)


if __name__=="__main__":
    unittest.main()
