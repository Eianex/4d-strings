"""Global descent of the two marked A24 sign-line norms, with integral lifts."""
import unittest
from functools import cache
from itertools import product
from math import isqrt

from sympy import Matrix, eye
from sympy import Rational as R

from test_mixed_six_a24_cusp import G, ibasis, kernel
from test_mixed_six_a24_one_cycle_discs import BUDGET, fiber, signvec, triples
from test_mixed_six_a24_one_cycle_gap import data
from test_mixed_six_a24_one_cycle_locus import fixed_norm
from test_mixed_six_a24_one_cycle_yukawa import SHIFT

# Matrices acting on the physical sign coordinates, norm 6x²-3u²-v².
B = Matrix([[-3,-2,0],[-4,-3,0],[0,0,-1]])
C = Matrix([[1,0,0],[0,R(-1,2),R(1,2)],[0,R(-3,2),R(-1,2)]])
BI = B.inv()
I = eye(3)  # noqa: E741
C2 = C**2
SIGN = Matrix.diag(6,-3,-1)
PAIRS = ((19,20),(21,22),(24,23))


def pair_permutation(perm):
    out = eye(32)
    for i, j in enumerate(perm):
        for a,b in zip(PAIRS[i], PAIRS[j], strict=False):
            out[a,a] = 0
            out[b,a] = 1
    return out


@cache
def frames():
    g,L,_,_,ps = data()
    linv = (L.T*L).inv()*L.T
    z = Matrix([1,0,-1,-1,0,1]+[0]*26)
    a = Matrix([0]*28+[1,1,0,0])
    W = z.row_join(-g*z)
    A = a.row_join(-g*a)
    S = W.row_join(A)
    dual = (S.T*G*S).inv()*S.T*G
    sig = Matrix.hstack(*(signvec(tuple(I[:,j])) for j in range(3)))
    siginv = SIGN.inv()*sig.T*G
    return g,L,linv,W,A,dual,sig,siginv,ps


def generators():
    g,L,linv,W,A,dual,sig,siginv,ps = frames()
    # On Phi6 multiplication by omega is -g. Alpha=1-omega, beta=-1.
    v = W*Matrix([1,-1]) + 2*A*Matrix([-1,0])
    w = W*Matrix([-1,0]) + A*Matrix([2,1])
    phi6 = v.row_join(-g*v).row_join(w.row_join(-g*w))
    compensator = (phi6-W.row_join(A))*dual + (g**2-eye(32))*L*ps[2]*linv
    # Boost times reflection in v, with the latter compensated on left pairs P,Q.
    boost = pair_permutation((1,0,2)) + sig*(B-I)*siginv + compensator
    cycle = pair_permutation((1,2,0)) + sig*(C-I)*siginv
    return boost,cycle


def key(v):
    return abs(v[0])


def canonical(v):
    x,u,w = v
    return (x,u,w) if x>0 else (-x,-u,-w)


def reduced(v, n):
    while abs(v[0]) > (1 if n == 6 else 2):
        options = [tuple(M*rot*Matrix(v)) for M,rot in product((B,BI),(I,C,C2))]
        best=min(options,key=key)
        assert abs(best[0]) < abs(v[0])
        v=best
    v=canonical(v)
    if n == 6:
        assert v==(1,0,0)
        return v
    target=(2,2,0)
    candidates=[tuple(rot*Matrix(v)) for rot in (I,C,C2)]
    if target in candidates:
        return target
    assert (2,-2,0) in candidates
    assert canonical(tuple(B*Matrix([2,-2,0]))) == target
    return target


class TestA24Phi2Duality(unittest.TestCase):
    def test_exact_sign_lattice_and_four_fibers(self):
        g,L,linv,W,A,dual,sig,siginv,ps = frames()
        P2 = L*ps[1]*linv
        self.assertEqual(P2, sig*siginv)
        cols = (L*kernel(eye(28)-ps[1]))[[0,28,31],:]
        self.assertEqual(ibasis(cols), Matrix([[1,0,0],[0,2,1],[0,0,1]]))
        for _,q,_ in triples():
            v,f = fiber(2,q)
            n = 36*(BUDGET[2]-fixed_norm(q))
            self.assertIn(n,(6,12))
            for w in (6*Matrix(v),*(6*f[:,j] for j in range(3))):
                self.assertTrue(all(x.q==1 for x in w))
                self.assertEqual((w[1]-w[2])%2,0)

    def test_the_two_generators_preserve_the_glue_and_shifts(self):
        g,L,linv,W,A,dual,sig,siginv,ps = frames()
        fixed=L*kernel((g-eye(32))*L)
        V=Matrix(SHIFT+(0,)*7)/6
        for M,T in zip(generators(),(B,C), strict=False):
            U=linv*M*L
            self.assertEqual(L*U,M*L)
            self.assertTrue(all(x.q==1 for x in U))
            self.assertEqual(abs(U.det()),1)
            self.assertEqual(M.T*G*M,G)
            self.assertEqual(M*g,g*M)
            self.assertTrue(all(x.q==1 for x in V.T*(M-eye(32))*fixed))
            self.assertEqual(M*sig,sig*T)
            # Orientation of the right/negative sign plane with the future convention.
            self.assertGreater(T.det()*T[0,0],0)
        self.assertEqual(C**3,I)

    def test_descent_and_first_shells(self):
        self.assertEqual(BI[0,:], Matrix([[-3,2,0]]))
        for n in (6,12):
            count=0
            for x in range(1,26):
                r=6*x*x-n
                if r<0:continue  # noqa: E701
                for u in range(-isqrt(r//3),isqrt(r//3)+1):
                    a=r-3*u*u
                    v=isqrt(a)
                    if a!=v*v or (u-v)%2:continue  # noqa: E701
                    for w in {v,-v}:
                        self.assertEqual(reduced((x,u,w),n),(1,0,0) if n==6 else (2,2,0))
                        count+=1
            self.assertGreater(count,20)


if __name__ == "__main__":
    unittest.main()
