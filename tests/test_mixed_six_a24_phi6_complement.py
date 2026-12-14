"""Finite lattice and Gaussian checks in the elliptic left Cartan."""
import unittest
from functools import cache

from sympy import ZZ, I, Integer, Matrix, eye, sqrt
from sympy import Rational as R
from sympy.matrices.normalforms import smith_normal_decomp

from test_mixed_six_a24_cusp import G, ibasis, kernel
from test_mixed_six_a24_one_cycle_discs import signvec
from test_mixed_six_a24_phi2_duality import frames
from test_mixed_six_a24_phi6_right_ground import a_seeds


def gram(B):
    return B.T*G*B


def projector(B):
    return B*gram(B).inv()*B.T*G


def atlas(P,L):
    return L*kernel((eye(32)-P)*L)


def coordinates(L,B):
    M=(L.T*L).inv()*L.T*B
    assert L*M==B
    return M


def smith(A):
    assert all(x.q==1 for x in A)
    D,S,T=smith_normal_decomp(A.applyfunc(Integer),domain=ZZ)
    assert S*A*T==D
    r=A.rank()
    return r,[abs(D[i,i]) for i in range(r) if abs(D[i,i])!=1]


@cache
def cartan(w):
    g,L,Li,W,A,_,_,_,ps=frames()
    R0=W+w*A
    N=W+2*w*A
    b,c=R0[:,1],-2*R0[:,0]-R0[:,1]
    F=L*ps[0]*Li+projector(b)
    P2=L*ps[1]*Li+projector(c)
    P3=L*ps[2]*Li
    g0=g*(eye(32)-projector(R0))+projector(b)-projector(c)
    return g0,L,Li,F,P2,P3,projector(N)


class TestA24EllipticComplement(unittest.TestCase):
    def test_new_cartan_has_no_degenerate_ground_at_fixed_full_momentum(self):
        for w in (-1,1):
            g,L,Li,F,P2,P3,PN=cartan(w)
            self.assertEqual(F+P2+P3+PN,L*Li)
            self.assertEqual(g**6*L,L)
            self.assertEqual((g*L).T*G*(g*L),gram(L))
            for k,rank in ((1,10),(2,6),(3,6)):
                D=Li*(eye(32)-g**(6-k))*L
                self.assertEqual(smith(D),(rank,[]))

    def test_complete_complement_moving_lattice_and_common_lifts(self):
        for w in (-1,1):
            g,L,_,F,P2,P3,PN=cartan(w)
            D2,D3=atlas(P2,L),atlas(P3,L)
            C=atlas(P2+P3,L)
            self.assertEqual(ibasis(C),ibasis(Matrix.hstack(D2,D3)))
            C0=atlas(F,L)
            H2,H3=atlas(F+P2,L),atlas(F+P3,L)
            self.assertEqual((C0.cols,D2.cols,D3.cols),(18,4,4))
            for h,D,P in ((H2,D2,P2),(H3,D3,P3)):
                # Any operator of the pure moving block has a preimage
                # in the sublattice fixed by the third leg's rotation.
                self.assertEqual(ibasis((eye(32)-g**5)*h),ibasis(D))
                self.assertEqual(g**5*h,(g**5*P+F)*h)
                # Full residual extension inside each H, not factored away.
                M=coordinates(h,Matrix.hstack(C0,D))
                self.assertEqual(smith(M),(22,[2,2,2,2] if P==P2 else [3,3]))
            self.assertEqual(g**4*H2,H2)
            self.assertEqual(g**3*H3,H3)

    def test_remaining_glue_is_generated_by_two_primary_links(self):
        for w in (-1,1):
            _,L,_,F,P2,P3,PN=cartan(w)
            D2,D3,N=(atlas(P,L) for P in (P2,P3,PN))
            H2,H3,K=(atlas(P,L) for P in (F+P2,F+P3,F+P2+P3))
            X,Y,T=(atlas(P,L) for P in (P2+PN,P3+PN,P2+P3+PN))
            self.assertEqual(ibasis(K),ibasis(Matrix.hstack(H2,H3)))
            self.assertEqual(ibasis(T),ibasis(Matrix.hstack(X,Y)))
            self.assertEqual(ibasis(L),ibasis(Matrix.hstack(H2,H3,X,Y)))
            self.assertEqual(smith(coordinates(X,Matrix.hstack(D2,N))),(6,[3]))
            self.assertEqual(smith(coordinates(Y,Matrix.hstack(D3,N))),(6,[2,2]))
            self.assertEqual(smith(coordinates(T,Matrix.hstack(D2,D3,N))),(10,[2,6]))
            self.assertEqual(smith(coordinates(L,Matrix.hstack(K,N))),(28,[2,6]))
            self.assertEqual(abs(gram(K).det()),12)
            self.assertEqual(abs(gram(D2).det()),48)
            self.assertEqual(abs(gram(D3).det()),36)
            g,L,Li,W,A,_,_,_,ps=frames()
            r=W+w*A
            c=-2*r[:,0]-r[:,1]
            oldD2=atlas(L*ps[1]*Li,L)
            self.assertEqual(smith(coordinates(D2,Matrix.hstack(oldD2,c))),(4,[3]))

    def test_marked_exponent_momenta_have_nonzero_oscillator_contractions(self):
        _,_,_,_,P2,P3,_=cartan(1)
        p=signvec((R(1,3),R(1,3),0))
        self.assertEqual(P2*p,p)
        self.assertEqual(gram(p)[0],R(1,3))
        q0=Matrix(a_seeds().pop())
        a=P3*q0
        self.assertTrue(not any(a[25:]))
        self.assertEqual(gram(a)[0],R(1,3))
        g,*_=cartan(1)
        w=(-1+I*sqrt(3))/2
        ea=(a+w*g*a+w**2*g**2*a)/3
        self.assertEqual((ea.conjugate().T*G*ea)[0].simplify(),R(1,6))
