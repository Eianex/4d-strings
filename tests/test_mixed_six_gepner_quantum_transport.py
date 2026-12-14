"""Finite charge/sector matching for the three marked Hesse legs."""
import unittest
from fractions import Fraction as F
from itertools import product

from sympy import Matrix, expand, symbols

from test_mixed_six_gepner_fermat_yukawa import (
    COVERS,
    X_A,
    X_B,
    X_R,
    Y_A,
    Y_B,
    Y_R,
)

CHARS = tuple(q for q in product(range(3),repeat=3) if sum(q)%3==0)
K3 = (0,0,0,0,0,0,1,1,1)
K12 = (1,1,1,-1,-1,-1,0,0,0)


def character(x,y,k):
    assert all((a+b)%2==0 for a,b in zip(x,y, strict=False))
    return -sum(w*((a+b)//2) for w,a,b in zip(k,x,y, strict=False))%3


def a_swap(q):
    return q[1],q[0],q[2]


def compose(g,h):
    q,e=g
    r,f=h
    if e:
        r=a_swap(r)
    return tuple((a+b)%3 for a,b in zip(q,r, strict=False)),e^f


def angles(q,swap):
    if not swap:
        return tuple(F(-a,3)%1 for a in q)
    mix=F(-(q[0]+q[1]),6)
    return (mix%1,(mix+F(1,2))%1,(F(1,2)-F(q[2],3))%1)


def vacuum(angles):
    return sum(min(v,1-v)/2 for v in angles)


class TestQuantumTransport(unittest.TestCase):
    def test_exact_sector_characters_and_spatial_product(self):
        k=tuple(K3[c[0]] for c in COVERS)
        self.assertEqual(character(X_R,Y_R,k),2)
        self.assertEqual(character(X_A,Y_A,k),2)
        self.assertEqual(character(X_B,Y_B,K3),2)
        self.assertEqual(character(X_B,Y_B,K12),1)
        b,=[q for q in CHARS if q[2]==2 and (q[0]-q[1])%3==1]
        self.assertEqual(b,(1,0,2))
        r,a=(b,1),((2,2,2),1)
        self.assertEqual(compose(compose(r,(b,0)),a),((0,0,0),0))
        self.assertEqual(X_B[3:6],Y_B[3:6])
        self.assertEqual(X_B[3:6],(0,0,0))

    def test_nonzero_spatial_l_holonomies_cancel(self):
        # Even generator J3 and odd J1−J2. With A spatial, only
        # the even line contributes to both invariants and coinvariants.
        for twist in (0,1):
            dims=2-twist
            for ell in product(range(3),repeat=dims):
                counts=[0,0,0]
                for temporal in product(range(3),repeat=dims):
                    counts[sum(a*b for a,b in zip(ell,temporal, strict=False))%3]+=1
                self.assertEqual(counts,[3**dims,0,0] if not any(ell) else [3**(dims-1)]*3)
        self.assertEqual({q[2] for q in CHARS if q==a_swap(q)},{0,1,2})
        self.assertEqual({tuple((a-b)%3 for a,b in zip(q,a_swap(q), strict=False)) for q in CHARS},
                         {(0,0,0),(1,2,0),(2,1,0)})

    def test_angles_weight_and_deformation_independent_vacuum(self):
        self.assertEqual(sorted(angles((2,2,2),1)),[F(1,3),F(5,6),F(5,6)])
        self.assertEqual(sorted(angles((1,1,1),1)),[F(1,6),F(1,6),F(2,3)])
        self.assertNotIn(0,angles((1,0,2),1))
        self.assertEqual(angles((1,0,2),0),(F(2,3),0,F(1,3)))
        for q,a in (((2,2,2),1),((1,0,2),1),((1,0,2),0)):
            v=angles(q,a)
            self.assertEqual(vacuum(v),F(1,3))
            self.assertEqual(vacuum(tuple((-x)%1 for x in v)),F(1,3))

    def test_hessian_class_matches_the_same_marginal_on_smooth_hesse(self):
        x,y,z,t=symbols("x y z t")
        h=Matrix([[6*x,t*z,t*y],[t*z,6*y,t*x],[t*y,t*x,6*z]]).det()
        w=x**3+y**3+z**3+t*x*y*z
        self.assertEqual(expand(h+6*t*t*w-8*(27+t**3)*x*y*z),0)

    def test_obstruction_to_extra_character_of_commuting_lifts(self):
        from sympy import eye

        from test_mixed_six_gepner_quantum_narain import M
        self.assertEqual((eye(4)-M)**2,-3*M)
        self.assertEqual((eye(4)-M).det(),9)
        self.assertEqual(pow(2,-1,3),2)


if __name__=="__main__":
    unittest.main()
