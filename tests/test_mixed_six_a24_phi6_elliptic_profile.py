"""Charge separator for the marked Q lines and a rigid interval profile."""
import unittest
from collections import Counter

from sympy import Matrix, cos, diff, exp, integrate, pi, simplify, sin, symbols
from sympy import Rational as R

from test_mixed_six_a24_one_cycle_discs import chargevec, signvec
from test_mixed_six_a24_phi6_elliptic_fi import D6, SUPPORT, B, G, chiral, marked_legs, vsum
from test_mixed_six_a24_phi6_elliptic_odd_fi import light_odd_bulk, support_tags, traces
from test_mixed_six_a24_phi6_elliptic_radius import orthogonal, plane


def gauge_vector(q):
    return chargevec(Matrix(q[:17]))+R(q[-1],12)*B


def charge_pair(x,y):
    return (gauge_vector(x).T*G*gauge_vector(y))[0]


def marked():
    return {q[-1]: q for k,q in marked_legs() if k==2}


def local_vector():
    v=vsum(tuple(d*(-1)**j for d,j in zip(D6,support_tags(), strict=False)), SUPPORT)
    return tuple(48*x+t10-t11+t30-t31 for x,t10,t11,t30,t31 in
                 zip(v,traces(1,0),traces(1,1),traces(3,0),traces(3,1), strict=False))


class TestA24EllipticProfile(unittest.TestCase):
    def test_radius_plane_data_for_alignment(self):
        g,_,Fix,*_=chiral()
        c,s=plane()
        a=(s+c)/3
        self.assertEqual(g**2*a,a)
        self.assertEqual(g*a,-a)
        self.assertTrue(orthogonal(signvec((R(1,3),R(1,3),0))))
        for q in marked().values():
            p=gauge_vector(q)
            self.assertEqual(Fix*p,p)
            self.assertTrue(orthogonal(p))

    def test_charge_separator_no_two_neutral_Qs(self):
        Q=marked()
        w=vsum((7,-4),(Q[4],Q[-8]))
        D=local_vector()
        self.assertEqual(tuple(charge_pair(Q[q],D) for q in (4,-8)),(R(172,9),R(40,9)))
        self.assertEqual(charge_pair(w,D),116)
        bulk=light_odd_bulk(2)
        vals=Counter()
        for q,n in bulk.items():
            vals[charge_pair(w,q)]+=n
        self.assertEqual(vals,{0:24,-1:30,-2:2,-3:6,-4:2})
        self.assertEqual(sum(abs(a)*n for a,n in vals.items()),60)
        # 7 f+ -4 f- >= 56 implies at least one magnitude >= 56/11.
        self.assertEqual((116-60)/R(11),R(56,11))

    def test_constant_interval_profile_gap_and_endpoint_norm(self):
        y,L=symbols('y L',positive=True)
        b=symbols('b',real=True,nonzero=True)
        j=symbols('j',positive=True,integer=True)
        k=j*pi/L
        u=cos(k*y)+b/k*sin(k*y)
        for pos in (0,L):
            self.assertEqual(simplify((diff(u,y)-b*u).subs(y,pos)),0)
        self.assertEqual(simplify(-diff(u,y,2)+b*b*u-(k*k+b*b)*u),0)
        self.assertEqual(simplify(integrate(u*u,(y,0,L))-L*(1+b*b/k**2)/2),0)
        z=exp(b*y)
        self.assertEqual(diff(z,y)-b*z,0)
        self.assertEqual(simplify(integrate(z*z,(y,0,L))-(exp(2*b*L)-1)/(2*b)),0)

    def test_reflection_trace_depends_on_harmonic_parity(self):
        # T: p -> p+1 and R: p -> -p. Conjugate T^(m+2n) R by T^n.
        p,m,n=symbols('p m n')
        self.assertEqual(-n + (m+2*n) - (p+n),m-p)
        self.assertEqual((m+2*n)/2-n,m/2)
