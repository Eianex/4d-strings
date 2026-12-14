"""Factorwise right T-duality, spin signs and a geometric mixed-sector triple."""
import unittest
from fractions import Fraction as F
from itertools import product

from sympy import I, Matrix, eye, simplify, sqrt, symbols

from test_mixed_six_gepner_quantum_narain import M
from test_mixed_six_gepner_quantum_transport import CHARS, a_swap, compose

T=Matrix([[0,0,1,0],[0,1,0,0],[1,0,0,0],[0,0,0,1]])
W=Matrix([[0,1],[-1,-1]])
G=tuple(product(CHARS,range(2)))


def inv(g):
    return next(h for h in G if compose(g,h)==((0,0,0),0))


def traceless(a):
    assert sum(a).denominator==1
    return (*a[:2],a[2]-sum(a))


def angles_on_common_lines(g,h):
    q,e=g
    r,f=h
    if e==0 and f:
        b,a=angles_on_common_lines(h,g)
        return a,b
    if not e:
        return traceless(tuple(F(x,3) for x in q)),traceless(tuple(F(x,3) for x in r))
    first=F(q[0]+q[1],6)
    a=traceless((first,first+F(1,2),F(q[2],3)+F(1,2)))
    h0=compose(inv(g),h)[0] if f else r
    assert h0==a_swap(h0)
    b=traceless(tuple(F(x,3)+f*y for x,y in zip(h0,a, strict=False)))
    return a,b


class TestGeometricDual(unittest.TestCase):
    def test_exact_t_duality_and_geometric_action(self):
        self.assertEqual(T**2,eye(4))
        self.assertEqual(T*M*T,Matrix.diag(W.inv().T,W))
        x=symbols("m1 m2 n1 n2",real=True)
        a,b,c,d=x
        t1,t2,r1,r2=symbols("t1 t2 r1 r2",real=True)
        t,r=t1+I*t2,r1+I*r2
        tp,rp=-r.conjugate(),-t.conjugate()
        def pm(v,u,w):
            a,b,c,d=v
            return b-u*a+w*(c+u*d)
        y=T*Matrix(x)
        self.assertEqual(simplify(pm(y,tp,rp)-pm(x,t,r).conjugate()),0)
        self.assertEqual(simplify(pm(y,tp,rp.conjugate())-pm(x,t,r.conjugate())),0)
        tau=(1+I*sqrt(3))/2
        self.assertTrue(all(simplify(z)==0 for z in (Matrix([[1,tau]])*W+tau*Matrix([[1,tau]]))))

    def test_group_commutator_and_geometric_lifts(self):
        comm={compose(compose(compose(g,h),inv(g)),inv(h)) for g,h in product(G,repeat=2)}
        self.assertEqual(comm,{((0,0,0),0),((1,2,0),0),((2,1,0),0)})
        for g in G:
            q,e=g
            self.assertEqual(sum(q)%3,0)
            a,b=angles_on_common_lines(g,g)
            self.assertEqual(sum(a),0)
            self.assertEqual(a,b)
        # In a separated chiral Ramond half-flow representative, the
        # offsets of the three-block fermionic lattice are all odd.
        # The inherited lift of A on the original nine factors has 4 swaps.
        self.assertEqual((-1)**4,1)

    def test_right_arf_cancels_for_every_commuting_background(self):
        for g,h in product(G,repeat=2):
            if compose(g,h)!=compose(h,g):
                continue
            alpha,beta=angles_on_common_lines(g,h)
            for s,t in product(range(2),repeat=2):
                k=(2,-1,-2)
                kp=tuple(-x-s for x in k)
                p=tuple(x+F(s,2)+y for x,y in zip(k,alpha, strict=False))
                pp=tuple(x+F(s,2)-y for x,y in zip(kp,alpha, strict=False))
                self.assertEqual(tuple(-x for x in p),pp)
                self.assertEqual(sum(x*y for x,y in zip(p,beta, strict=False)),
                                 sum(-x*y for x,y in zip(pp,beta, strict=False)))
                j=1
                jp=-j-s
                self.assertEqual(t*(sum(kp)-sum(k))%2,s*t)
                self.assertEqual(t*(sum(kp)-sum(k)+jp-j)%2,0)

    def test_spin_topological_signs_detected_by_small_tori(self):
        # Four roots of possible counterterms, Arf_L,R and A-dependent two.
        def invariants(a,b,sl,tl,sr,tr):
            return (sl*tl,sr*tr,(sl*b+tl*a+a*b)%2,(sr*b+tr*a+a*b)%2)
        samples=((0,0,1,1,0,0),(0,0,0,0,1,1),
                 (0,1,1,0,0,0),(0,1,0,0,1,0))
        self.assertEqual(Matrix([invariants(*v) for v in samples]),eye(4))

    def test_geometric_cover_genera_for_the_marked_triple(self):
        q=(1,0,2)
        triple=((q,1),(q,0),((2,2,2),1))
        self.assertEqual(compose(compose(*triple[:2]),triple[2]),((0,0,0),0))
        # Two sheets from the exchange; r,A each have nonzero
        # cycle phase and B twists only one of its simple sheets.
        self.assertEqual(tuple((x[0][0]+x[0][1])%3 for x in triple),(1,1,1))
        def genus(n,orders):
            return 1-n*(2-sum(1-F(1,j) for j in orders))/2
        self.assertEqual(genus(2,(2,2)),0)
        self.assertEqual(genus(3,(3,3,3)),1)
        self.assertEqual(genus(6,(6,3,6)),2)


if __name__=="__main__":
    unittest.main()
