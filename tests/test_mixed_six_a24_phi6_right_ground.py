"""Finite right-moving vacuum labels for the marked A24 Yukawa."""
import unittest
from functools import cache
from itertools import product

from sympy import ZZ, Integer, Matrix, eye
from sympy import Rational as R
from sympy.matrices.normalforms import smith_normal_decomp

from test_mixed_six_a24_cusp import G, ibasis, kernel
from test_mixed_six_a24_one_cycle_discs import chargevec, fiber, sector, signvec, triples
from test_mixed_six_a24_phi2_duality import frames
from test_mixed_six_a24_phi6_current import physical_sign_fibers


@cache
def smith(k):
    g,L,Li,*_=frames()
    s=g**(6-k)
    M=Li*(eye(32)-s)*L
    assert all(t.q==1 for t in M)
    D,S,T=smith_normal_decomp(M.applyfunc(Integer),domain=ZZ)
    assert S*M*T == D
    return s,M.rank(),D,S,T


def right_plane(w):
    g,L,Li,W,A,_,_,_,ps=frames()
    N=W+2*w*A
    assert ibasis(L*kernel((eye(28)-ps[3]).col_join((W+w*A).T*G*L)))==ibasis(N)
    return N


def fixed_lifts(k,N):
    g,L,Li,_,_,_,_,_,ps=frames()
    s,r,D,S,T=smith(k)
    rhs=S*Li*N
    c=Matrix(r,N.cols,lambda i,j:rhs[i,j]/D[i,i])
    assert not any(rhs[r:,:]) and all(x.q==1 for x in c)
    ell=L*T[:,:r]*c
    assert (eye(32)-s)*ell==N
    E=sum((s**j for j in range(6//k)),Matrix.zeros(32))/(6//k)
    return E*ell


def a_seeds():
    q,=set(t[2] for t in triples())
    v,b=fiber(3,q)
    assert v==(R(1,6),R(1,6),0,0) and b==Matrix.diag(R(1,2),R(1,2),1,1)
    # Right-fixed momentum zero at the reference Phi3 metric. From
    # x²+xy+y²=1/12 one gets |x|,|y|<=1/3 by completing either square.
    pairs=[(x,y) for x,y in product((R(-1,3),R(1,6)),repeat=2)
           if x*x+x*y+y*y==R(1,12)]
    return {tuple(chargevec(Matrix(q))+Matrix([x,y,-x-y]*2+[0]*26))
            for x,y in pairs}


class TestA24RightGround(unittest.TestCase):
    def test_sizes_and_commutator_of_global_ground_spaces(self):
        g,L,*_=frames()
        self.assertEqual(abs((L.T*G*L).det()),1)
        for k,r0,factors in ((1,11,[]),(2,8,[]),(3,7,[2,2])):
            s,r,D,S,_=smith(k)
            self.assertEqual(r,r0)
            idx=[i for i in range(r) if D[i,i]!=1]
            self.assertEqual([D[i,i] for i in idx],factors)
            if k==3:
                u,v=[L*S.inv()[:,i] for i in idx]
                self.assertEqual(s*u,-u)
                self.assertEqual(s*v,-v)
                self.assertEqual((u.T*G*v)[0]%2,1)  # Pauli, not four 1D states

    def test_right_central_characters_at_q_sign_fibers(self):
        g,L,Li,*_=frames()
        p0=sector(2)[0]
        self.assertEqual(g*p0,p0)
        for w in (-1,1):
            N=right_plane(w)
            self.assertEqual(-N.T*G*N,Matrix([[4,-2],[-2,4]]))
            M=(N.T*G*N).inv()*N.T*G*g*N
            self.assertEqual(N*M,g*N)
            n=eye(2)-M**-2
            self.assertEqual(n.det(),3)
            self.assertEqual(tuple(n.inv()*Matrix([1,-1])),(1,0))
            self.assertEqual(tuple(n.inv()*Matrix([1,1])),(R(1,3),R(2,3)))
            self.assertTrue(all(x.q==1 for x in (-N.T*G*N)*n.inv()))
            F=fixed_lifts(2,N)
            for q,m,sg in physical_sign_fibers():
                p=chargevec(Matrix(q))+sg*signvec(m)
                val=tuple(x%1 for x in -F.T*G*(p-p0))
                expected=R(0) if w==-1 and m[1]!=0 else R(sg,3)%1
                self.assertEqual(val,(expected,expected))

    def test_a_weyl_reversal_commutes_with_its_twist(self):
        # In the Fourier Cartan, g³ is X -> -S X^T S. The fixed
        # SO(3) element -S reverses b but not the reflected Cartan c.
        S=Matrix([[1,0,0],[0,0,1],[0,1,0]])
        W=-S
        b=Matrix.diag(0,1,-1)
        c=Matrix.diag(-2,1,1)
        self.assertEqual(W.det(),1)
        self.assertEqual(W.T*S*W,S)
        self.assertEqual(W*b*W.inv(),-b)
        self.assertEqual(W*c*W.inv(),c)

    def test_a_vacuum_labels_and_single_diagonal_orbit(self):
        g,L,*_=frames()
        p0=sector(3)[0]
        self.assertEqual(g*p0,p0)
        seeds=a_seeds()
        p=Matrix(max(seeds, key=lambda a:a[1]+a[0]))
        self.assertEqual({tuple(g**j*p) for j in range(3)},seeds)
        for w in (-1,1):
            N=right_plane(w)
            self.assertEqual(g**3*N,-N)
            self.assertTrue(all(x%2==0 for x in N.T*G*N))
            F=fixed_lifts(3,N)
            self.assertEqual([tuple(x%1 for x in -F.T*G*(g**j*p-p0)) for j in range(3)],
                             [(R(1,2),0),(R(1,2),R(1,2)),(0,R(1,2))])
        # Projection cannot cancel a coefficient by summing distinct orbit
        # representatives: all pairs of projected seeds are diagonal images.
        self.assertEqual({(j%2,j%3) for j in range(6)},set(product(range(2),range(3))))
