"""Exact marked Yukawa rank and ratio data in unit two-point normalization."""
import unittest
from fractions import Fraction as F

from sympy import I, Matrix, sqrt
from sympy import Rational as R

from test_mixed_six_a24_cusp import G
from test_mixed_six_a24_one_cycle_discs import signvec
from test_mixed_six_a24_phi2_duality import frames
from test_mixed_six_a24_phi6_chiral_graph import chiral
from test_mixed_six_a24_phi6_complement import atlas, coordinates, gram
from test_mixed_six_a24_phi6_current import lc_shell
from test_mixed_six_a24_phi6_right_ground import a_seeds


class TestA24EllipticRatio(unittest.TestCase):
    def test_fixed_root_transfer_preserves_other_fock_factors(self):
        _,L,Fix,PL,_,_=chiral()
        AL=atlas(PL,L)
        _,_,_,W,A,*_=frames()
        root=(W+A)[:,1]
        self.assertEqual(Fix*root,root)
        self.assertTrue(all(x.q==1 for x in coordinates(AL,root)))
        p,q,a=(R(5,12)*root,-2*root/3,-3*root/4)
        self.assertEqual(p+q+a+root,Matrix.zeros(32,1))
        self.assertEqual((root.T*G*q)[0],-R(4,3))
        self.assertEqual((root.T*G*a)[0],-R(3,2))

    def test_six_columns_and_two_nonzero_entries(self):
        # q_A is doubled for legible integer labels here.
        sign=[(2*q,"sign") for q,_,_ in lc_shell(3,F(0))]
        in_phi6=[(2*q,"c" if exc else "exponent")
                 for q,exc,_ in lc_shell(3,F(1,2))]
        cols=sorted(sign+in_phi6)
        self.assertEqual(cols,[(-3,"exponent"),(-1,"c"),(-1,"sign"),
                               (1,"c"),(1,"sign"),(3,"exponent")])
        qQ=[F(-4,3),F(2,3)]  # class zero left in both local grades
        nonzero={(r,cc) for r,q in enumerate(qQ) for cc,(a,kind) in enumerate(cols)
                 if F(5,6)+q+a/2==0 and kind!="c"}
        self.assertEqual(nonzero,{(0,4),(1,0)})

    def test_normalized_one_oscillator_contractions(self):
        g,_,_,_,_,_=chiral()
        p=signvec((R(1,3),R(1,3),0))
        _,L,Li,_,_,_,_,_,ps=frames()
        p3=L*ps[2]*Li*Matrix(a_seeds().pop())
        w=(-1+I*sqrt(3))/2
        e=(p3+w*g*p3+w**2*g**2*p3)/3
        norm2=gram(p)[0]/R(1,2)
        norm3=(e.conjugate().T*G*e)[0].simplify()/R(1,3)
        self.assertEqual((norm2,norm3,norm2/norm3),(R(2,3),R(1,2),R(4,3)))
        Y=Matrix([[0,0,0,0,sqrt(norm2),0],[sqrt(norm3),0,0,0,0,0]])
        self.assertEqual(Y*Y.T,Matrix.diag(R(2,3),R(1,2)))
