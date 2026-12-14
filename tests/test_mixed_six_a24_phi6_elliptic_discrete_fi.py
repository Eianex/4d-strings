"""Finite charge lattices and instanton tests of the elliptic FI support."""
import unittest
from collections import Counter

from sympy import Matrix
from sympy import Rational as R

from test_mixed_six_a24_phi6_complement import coordinates, ibasis, smith
from test_mixed_six_a24_phi6_elliptic_bulk5 import rep
from test_mixed_six_a24_phi6_elliptic_fi import (
    SUPPORT,
    TR,
    ch,
    charge,
    chiral,
    conservative_selection,
    marked_fibers,
    marked_legs,
    vsum,
)
from test_mixed_six_a24_phi6_elliptic_light import residual, spectrum

TRIAL = Matrix([[0,R(1,30),*([-R(1,60)]*10),R(1,20),0,0,R(1,12),R(1,20),-R(1,6)]])
SIX = Matrix([[
    R(3,20),R(7,20),R(3,20),R(1,4),R(1,20),R(3,20),-R(1,20),-R(1,20),
    -R(17,20),R(1,20),-R(3,20),-R(1,4),R(11,20),R(3,20),R(3,20),
    -R(2,3),-R(7,15),1,
]])
ROOTS = Matrix(18,10,lambda i,j:60*(int(i==j+1)-int(i==j+2)))
VEVS = Matrix(SUPPORT).T
AX = Matrix((*ch(TR),-240))/12


def electric():
    _,L,*_=chiral()
    cols=[L[:,i] for i in range(L.cols)]
    return ibasis(Matrix.hstack(*(Matrix(charge(p)) for p in cols+list(marked_fibers()))))


def pure(k,q):
    return ((SIX*Matrix(q))[0]+k)%6


class TestA24EllipticDiscreteFI(unittest.TestCase):
    def test_triality_of_higgs_only_is_screened_by_axion(self):
        el=electric()
        ds=spectrum()
        light=ibasis(Matrix.hstack(*(Matrix(q) for row in ds.values() for q in row)))
        self.assertEqual(abs(coordinates(el,light).det()),1)
        self.assertEqual(smith(coordinates(el,VEVS)),(6,[3]))
        self.assertEqual(smith(coordinates(el,VEVS.row_join(ROOTS))),(16,[3]))
        self.assertEqual(smith(coordinates(el,VEVS.row_join(AX))),(6,[]))
        v=Matrix([48]+[-12]*13+[60,0,0,0])
        self.assertTrue(all(x.q==1 for x in coordinates(el,v)))
        self.assertEqual(3*v,VEVS*Matrix([4,-6,1,4,2,1]))
        self.assertTrue(all(x.q==1 for x in TRIAL*el))
        self.assertEqual((TRIAL*v)[0]%3,1)
        self.assertEqual((TRIAL*AX)[0]%3,2)
        self.assertTrue(all(x%3==0 for x in TRIAL*VEVS))
        self.assertTrue(all(x%3==0 for x in TRIAL*ROOTS))

    def test_instanton_charge_and_surviving_diagonal(self):
        ds=spectrum()
        colored=[[(q,m) for q,m in row.items() if rep(q) in ("F","A")] for row in ds.values()]
        counts=tuple(sum(m for _,m in row)/R(11) for row in colored)
        self.assertEqual(counts,(2,9,1,5,3,0))
        pairs=[(q,m) for row in colored for q,m in row]
        self.assertEqual(Matrix(vsum(tuple(m for q,m in pairs),tuple(q for q,m in pairs)))/11,AX)
        shift=sum(k*n for k,n in enumerate(counts))
        self.assertEqual(shift%6,2)
        E=electric()
        S=coordinates(E,VEVS).col_join(Matrix([[1]*6]))
        S=S.row_join(Matrix.zeros(18,1).col_join(Matrix([6])))
        self.assertEqual(smith(S),(7,[3,6]))
        S=S.row_join(coordinates(E,AX).col_join(Matrix([shift%6])))
        self.assertEqual(smith(S),(7,[6]))
        roots=coordinates(E,ROOTS).col_join(Matrix.zeros(1,10))
        self.assertEqual(smith(S.row_join(roots)),(17,[6]))
        self.assertTrue(all(x.q==1 for x in SIX*E))
        self.assertTrue(all(x%6==0 for x in SIX*ROOTS))
        self.assertTrue(all(pure(1,q)==0 for q in SUPPORT))
        self.assertEqual(pure(shift,AX),0)
        self.assertEqual(tuple(pure(k,q) for k,q in marked_legs()),(1,5,0,5,0))
        _,_,[(_,k,q,x)]=conservative_selection()
        self.assertEqual((pure(k,q),pure(2,x)),(0,0))
        # The action really has order six on P, a singlet of SU(11);
        # the component is also detected by projection to the quantum factor.

    def test_single_discrete_holonomy_and_pure_discrete_spin_anomaly(self):
        coeff=[0]*5
        ds=spectrum()
        sums=Counter()
        for k,row in ds.items():
            for q,m in row.items():
                r=rep(q)
                w={"F":1,"A":-1,"S":0}[r]
                d=11 if w else 1
                x,u=residual(q)
                j=R(u+w,11)
                z=pure(k,q)
                self.assertEqual(j.q,1)
                self.assertEqual(z.q,1)
                # The gauge group tested is U(11) x U(1)_x. C=c1(E).
                # X²/2, XC, C²/2, c2(E), -p1/24 are the spin-index terms.
                mon=(d*x*x,x*(w-d*j),d*j*j-2*w*j+int(w!=0),-int(w!=0),d)
                coeff=[a+R(m,d)*z*b for a,b in zip(coeff,mon,strict=True)]
                for power in (1,3):
                    sums[power]+=m*z**power
        self.assertEqual(tuple(coeff),(612,324,690,-12,468))
        self.assertTrue(all(a%6==0 for a in coeff))
        self.assertEqual(dict(sums),{1:468,3:9396})
        # Dai–Freed invariants for the untwisted Spin x Z6 group.
        self.assertEqual((2*sums[1]%6,56*sums[3]%36),(0,0))

    def test_quadratic_discrete_mixed_lens_controls(self):
        for lift, expected in ((0,(0,72)),(3,(0,0))):
            coeff=[0,0]
            for k,row in spectrum().items():
                for q,m in row.items():
                    w={"F":1,"A":-1,"S":0}[rep(q)]
                    d=11 if w else 1
                    x,u=residual(q)
                    j=R(u+w,11)
                    z=(pure(k,q)+lift)%6
                    beta=z*(6-z)-lift*(6-lift)
                    coeff[0]+=R(m,d)*beta*d*x
                    coeff[1]+=R(m,d)*beta*(w-d*j)
            # 12 times the relative eta invariant on L(6;1,1) times S²
            # with unit flux in x or in the determinant, respectively.
            self.assertEqual(tuple(coeff),expected)
            self.assertTrue(all(c%12==0 for c in coeff))
