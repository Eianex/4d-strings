"""Exact Eisenstein shells and classical covers of the geometric marked triple."""
import unittest
from fractions import Fraction as F
from itertools import product
from math import factorial

from sympy import I, simplify, sqrt, symbols


def mul(x,y):
    a,b=x
    c,d=y
    return a*c-b*d,a*d+b*c-b*d


def bar(x):
    a,b=x
    return a-b,-b


def power(x,n):
    out=(1,0)
    for _ in range(n):
        out=mul(out,x)
    return out


def shell(k,n):
    return [(a,b) for a,b in product(range(-7,8),repeat=2)
            if (a+b)%3==k and a*a-a*b+b*b==n]


def moment(points,m,n):
    out=[mul(power(x,m),power(bar(x),n)) for x in points]
    return tuple(map(sum,zip(*out, strict=False)))


class TestClassicalTheta(unittest.TestCase):
    def test_allowed_fixed_point_labels_and_slopes(self):
        image={(d,(d+c)%3,(d-c)%3) for d,c in product(range(3),repeat=2)}
        self.assertEqual(image,{v for v in product(range(3),repeat=3) if sum(v)%3==0})
        self.assertEqual(len(image),9)
        self.assertEqual(len({(v,v,v,0) for v in range(3)}),3)
        self.assertEqual(len({(*v,k) for v in image for k in range(3)}),27)

    def test_genus_two_primitive_character_elliptic_quotient(self):
        x,y=symbols("x y",nonzero=True)
        a,b=x**-2,y*x**-3
        self.assertEqual(simplify(b*b-a**3-1-(y*y-x**6-1)/x**6),0)
        self.assertEqual((a.subs(x,-x),b.subs({x:-x,y:-y})),(a,b))
        z=(1+I*sqrt(3))/2
        self.assertEqual(simplify(z**6),1)
        self.assertEqual(simplify(z**3),-1)
        self.assertEqual(simplify(z**-2/(z**-3)-z),0)  # da/b character
        self.assertNotEqual(simplify(z**2-z.conjugate()),0)
        self.assertEqual(F(2,6),F(1,3))

    def test_leading_moments_and_unit_selection(self):
        self.assertEqual([len(shell(k,1)) for k in range(3)],[0,3,3])
        self.assertEqual(len(shell(0,3)),6)
        for k,r,m,n in product(range(3),range(1,14),range(5),range(5)):
            pts=shell(k,r)
            if not pts or m+n>4:
                continue
            period=6 if k==0 else 3
            if (m-n)%period:
                self.assertEqual(moment(pts,m,n),(0,0))
            if (r==1 and k!=0 or r==3 and k==0) and (m-n)%period==0:
                u,v=moment(pts,m,n)
                self.assertEqual(u*u+v*v-u*v,len(pts)**2*r**(m+n))

    def test_rational_uniform_tails(self):
        # π*sqrt(3)/3 > 1.81 and exp(1.81) > 6 from partial Taylor sum.
        self.assertGreater(F(314,100)*F(1732,1000)/3,F(181,100))
        self.assertGreater(sum(F(181,100)**i/factorial(i) for i in range(8)),6)
        t=F(1,216)
        s0=t/(1-t)
        s1=t/(1-t)**2
        s2=t*(1+t)/(1-t)**3
        s3=t*(1+4*t+t*t)/(1-t)**4
        constant=6*(3*s1+s0)
        nonzero_coset=2*(27*s3+36*s2+15*s1+2*s0)
        zero_coset_nonconstant=(3*s3+s2)/t-4
        self.assertLess(constant,F(1,8))
        self.assertLess(nonzero_coset,F(4,5))
        self.assertLess(zero_coset_nonconstant,F(1,6))


if __name__=="__main__":
    unittest.main()
