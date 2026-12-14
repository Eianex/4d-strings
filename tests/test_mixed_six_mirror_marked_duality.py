"""Marked T-duality in the product of two equal equilateral tori."""

import unittest
from fractions import Fraction as F
from itertools import permutations, product
from math import gcd

from test_mixed_six_mirror_enhancement import add, j, pair, rotate, scale, sub
from test_mixed_six_mirror_free_winding import P, dot


def metric(w):
    a, b = map(F,w)
    return a-b/2, b-a/2


def charge(g, s):
    a, b, c, d = g
    w, n = s
    return sub(scale(d,w),scale(c,j(n))), add(scale(b,j(w)),scale(a,n))


def kahler(g, k, beta):
    a, b, c, d = g
    mag2 = beta**2+3*k**2/4
    denom = c*c*mag2+2*c*d*beta+d*d
    return k/denom, (a*c*mag2+(a*d+b*c)*beta+b*d)/denom


def q(v):
    x, y = v
    return x*x+x*y+y*y


def lift(g, s):
    a,b,c,d = g
    w,n = s
    return (b*d*q(w)+a*c*q(n)+b*c*dot(w,n))%2


def tuple_add(x, y):
    return add(x[0],y[0]), add(x[1],y[1])


class TestMirrorMarkedDuality(unittest.TestCase):
    def test_integer_certificate_and_mark(self):
        for u,v in product(range(-22,23),repeat=2):
            if (u%3,v%3)!=(2,1) or gcd(u,v)!=1:
                continue
            n0 = next(x for x in range(abs(v)) if (1-u*x)%v==0)
            for n1 in (n0-v,n0,n0+v):
                n2 = (1-u*n1)//v
                g = n2+2*n1, 3*n1, (2*v-u)//3, v
                a,b,c,d = g
                self.assertEqual(a*d-b*c,1)
                self.assertEqual((a%3,b%3,d%3),(1,0,1))
                w,n = charge(g,(P,(0,1)))
                self.assertEqual((w,n),((F(u,3),F(v,3)),(n1,n2)))
                delta = tuple_add(charge(g,(P,(0,0))),(scale(-1,P),(0,0)))
                self.assertTrue(all(x.denominator==1 for x in delta[0]+delta[1]))
                k,beta = kahler(g,F(1),F(-3,2))
                self.assertEqual(k,F(3,u*u-u*v+v*v))
                self.assertEqual(n,add(scale(k,metric(w)),scale(beta,j(w))))
                self.assertEqual(dot(w,n),F(1,3))
        self.assertEqual(kahler((1,0,-1,1),F(1),F(-3,2)),(F(1,7),F(-9,14)))

    def test_bilinear_and_oriented_oscillator_transport(self):
        g_values = [(1,0,-1,1),(4,3,1,1),(1,3,0,1),(-2,3,1,-2)]
        for g in g_values:
            a,b,c,d = g
            self.assertEqual(a*d-b*c,1)
            k,beta = F(5,7),F(-9,8)
            kp,betap = kahler(g,k,beta)
            denom = k/kp
            for sign in (-1,1):
                def angular(v):
                    return sub(scale(d+c*beta,v),scale(sign*c*k,j(metric(v))))  # noqa: B023
                for i,j_ in product(((1,0),(0,1)),repeat=2):
                    self.assertEqual(dot(angular(i),metric(angular(j_))),denom*dot(i,metric(j_)))
                    s = i,add(scale(sign*k,metric(i)),scale(beta,j(i)))
                    t = j_,add(scale(sign*k,metric(j_)),scale(beta,j(j_)))
                    self.assertEqual(pair(charge(g,s),charge(g,t)),pair(s,t))
                    self.assertEqual(charge(g,rotate(s)),rotate(charge(g,s)))
                    wp,np = charge(g,s)
                    self.assertEqual(wp,angular(i))
                    self.assertEqual(np,add(scale(sign*kp,metric(wp)),scale(betap,j(wp))))
                x,y = angular((1,0)),angular((0,1))
                self.assertEqual(x[0]*y[1]-x[1]*y[0],denom)
                self.assertGreater(denom,0)

    def test_every_parity_cocycle_including_rotation(self):
        v = [(s[:2],s[2:]) for s in product(range(2),repeat=4)]
        classes = [g for g in product(range(2),repeat=4) if (g[0]*g[3]-g[1]*g[2])%2]
        self.assertEqual(len(classes),6)
        for g in classes:
            for x,y in product(v,repeat=2):
                mx,my = charge(g,x),charge(g,y)
                d = dot(mx[1],my[0])-dot(x[1],y[0])
                self.assertEqual((lift(g,tuple_add(x,y))-lift(g,x)-lift(g,y))%2,d%2)
                self.assertEqual(lift(g,rotate(x)),lift(g,x))

    def test_only_two_modular_pairings(self):
        # The vacuum equation for S forces each residual row/column sum to
        # one; check the resulting permutations on the labelled S,T data.
        viable = []
        for f in permutations(range(3)):
            if not all((i*i-f[i]**2)%3==0 for i in range(3)):
                continue
            if not all((i*j_-f[i]*f[j_])%3==0 for i,j_ in product(range(3),repeat=2)):
                continue
            viable.append(f)
        self.assertEqual(viable,[(0,1,2),(0,2,1)])
