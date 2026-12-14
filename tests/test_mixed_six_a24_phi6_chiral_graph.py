"""Chiral discriminants and projected twisted labels at the elliptic point."""
import unittest
from functools import cache

from sympy import Matrix, eye
from sympy import Rational as R

from test_mixed_six_a24_cusp import ibasis, unit
from test_mixed_six_a24_one_cycle_discs import signvec
from test_mixed_six_a24_phi2_duality import frames
from test_mixed_six_a24_phi6_complement import atlas, cartan, coordinates, gram, projector, smith


@cache
def chiral():
    g,L,Li,F,P2,P3,PN=cartan(1)
    _,_,_,W,A,*_=frames()
    rho=W+A
    c=-2*rho[:,0]-rho[:,1]
    positive_sign=signvec((R(1,3),R(1,3),0))
    right2=P2-projector(c)-projector(positive_sign)
    r3=Matrix.hstack(unit(32,25)-unit(32,26),unit(32,26)-unit(32,27))
    right3=projector(r3)
    PR=right2+right3+PN
    PL=L*Li-PR
    return g,L,F,PL,PR,(right2,right3,PN)


def average(g,k):
    return sum((g**((6-k)*j) for j in range(6//k)),Matrix.zeros(32))/(6//k)


class TestA24EllipticChiralGraph(unittest.TestCase):
    def test_pure_chiral_discriminants_and_right_product(self):
        g,L,F,PL,PR,parts=chiral()
        AL,AR=atlas(PL,L),atlas(PR,L)
        self.assertEqual((AL.cols,AR.cols),(22,6))
        self.assertEqual(ibasis(AR),ibasis(Matrix.hstack(*(atlas(P,L) for P in parts))))
        self.assertEqual(tuple(abs(gram(atlas(P,L)).det()) for P in parts),(24,3,12))
        for P,B in ((PL,AL),(PR,AR)):
            H=gram(B)
            self.assertEqual(abs(H.det()),864)
            self.assertEqual(smith(H)[1],[2,6,6,12])
            self.assertEqual(ibasis(P*L),ibasis(B*H.inv()))
            self.assertEqual(P*g*B,g*B)
        self.assertEqual(abs(coordinates(L,Matrix.hstack(AL,AR)).det()),864)
        self.assertEqual(F*AR,Matrix.zeros(32,6))

    def test_saturated_left_moving_lattices_and_projected_torsors(self):
        g,L,F,PL,PR,_=chiral()
        for P,pure_left in ((PL,True),(PR,False)):
            B=atlas(P,L)
            H=gram(B)
            for k,n,left_rank in ((1,12,4),(2,216,2),(3,48,2)):
                E=average(g,k)
                D=coordinates(B,(eye(32)-g**(6-k))*B)
                species=ibasis(Matrix.hstack(H,H*D*H.inv()))
                self.assertEqual(abs(species.det()),n)
                if pure_left:
                    self.assertEqual(smith(D),(left_rank,[]))
                    # The complete set of differences of left twisted labels
                    # is the fixed momentum projection of AL* / AL.
                    up,down=ibasis(E*B*H.inv()),ibasis(E*B)
                    self.assertEqual(abs(coordinates(up,down).det()),n)

    def test_right_character_pairings_have_correct_kernel_indices(self):
        g,L,_,_,_,parts=chiral()
        group_orders=[]
        for k in (1,2,3):
            order=1
            for P in parts:
                B=atlas(P,L)
                H=gram(B)
                s=coordinates(B,g**(6-k)*B)
                if s==eye(2):
                    order*=abs(H.det())
                else:
                    D=eye(2)-s
                    self.assertTrue(all(x.q==1 for x in D.inv().T*H))
                    order*=abs(D.det())
            group_orders.append(order)
        self.assertEqual(group_orders,[12,216,48])


    def test_two_marked_placements_keep_the_modules_and_total_charge(self):
        _,L,_,PL,PR,_=chiral()
        AL=atlas(PL,L)
        _,_,_,W,A,*_=frames()
        b=(W+A)[:,1]
        self.assertTrue(all(x.q==1 for x in coordinates(AL,b)))
        self.assertEqual(gram(b)[0],2)
        qP=R(5,6)
        for q,a in ((-R(4,3),R(1,2)),(R(2,3),-R(3,2))):
            self.assertEqual(qP+q+a,0)
        q0,q1=-2*b/3,b/3
        a0,a1=b/4,-3*b/4
        self.assertEqual(q1-q0,b)
        self.assertEqual(a1-a0,-b)
        self.assertEqual((gram(q0)[0]-gram(q1)[0])/2,R(1,3))
        self.assertEqual((gram(a1)[0]-gram(a0)[0])/2,R(1,2))
