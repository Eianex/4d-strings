"""Exact Narain charge and centralizer checks for the free B class."""

import unittest
from fractions import Fraction as Q
from itertools import product

from test_mixed_six_k3_quotient import mul
from test_mixed_six_mirror_affine import B, Z, centralizer, pure_components

P = (Q(2, 3), Q(1, 3))
SHIFT_CLASS = tuple(int(-6*x) % 6 for x in P)
V = (Q(0), Q(-1, 3), Q(0), Q(1, 3))
Q_NS = (0, 1, 0, 0)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=False))


def metric(w):
    a, b = w
    return (a-b/2,b-a/2)


def z_rotation(w):
    a,b=w
    return (-b,a-b)


class TestMirrorFreeWinding(unittest.TestCase):
    def test_right_hand_floor_and_projection_phase(self):
        for s in (Q(0), Q(1, 2)):
            weights = ((a+s for a in range(-2,3)) for _ in range(4))
            def allowed(q):
                return (sum(q) % 2 == 1) if s == 0 else (sum(q) % 2 == 0)  # noqa: B023
            energies = [sum((a+b)**2 for a,b in zip(q,V, strict=False))/2
                        for q in product(*weights) if allowed(q)]
            self.assertEqual(min(energies), Q(5, 18))
        self.assertEqual(sum((a+b)**2 for a,b in zip(Q_NS,V, strict=False))/2 + Q(2,9), Q(1,2))
        gauge_projection = Q(2,9)
        right_projection = dot(Q_NS,V)+dot(V,V)
        geometric_projection = dot((1,0),P)
        self.assertEqual((geometric_projection, gauge_projection-right_projection),
                         (Q(2,3),Q(1,3)))
        self.assertEqual((geometric_projection + gauge_projection-right_projection) % 1, 0)

    def test_only_integer_solutions_at_rational_radius(self):
        hits = {}
        for u,v in product(range(-18,19),repeat=2):
            if (u-v) % 3 != 1:
                continue
            m = u*u+u*v+v*v
            w = (Q(2*u+v,3), Q(u+2*v,3))
            self.assertEqual(tuple(2*p for p in metric(w)),(u,v))
            self.assertEqual(3*dot(w,metric(w)),m)
            self.assertGreaterEqual(m,1)
            for level in (0,1):
                scale = Q(2-level,m)
                n = tuple(scale*k for k in metric(w))
                if all(p.denominator == 1 for p in n):
                    hits[w] = (scale,n,level)
        w0,w1,w2=P,z_rotation(P),z_rotation(z_rotation(P))
        self.assertEqual(set(hits), {w0,w1,w2})
        self.assertEqual({q for q,_,_ in hits.values()},{2})
        self.assertEqual({ell for _,_,ell in hits.values()},{0})
        self.assertEqual(hits[P][1],(1,0))
        self.assertEqual(2*dot(P,metric(P)),Q(2,3))

    def test_no_fixed_locus_but_winding_orbit_under_full_centralizer(self):
        self.assertEqual(pure_components(B, SHIFT_CLASS, (0,0)), (0,0))
        def power(g,j):
            x=(0,0,0)
            for _ in range(j):
                x=mul(g,x)
            return x
        group = {mul(power(B,j),power(Z,k)) for j,k in product(range(3),repeat=2)}
        self.assertEqual(group,set(centralizer(B)))
        self.assertEqual(z_rotation(z_rotation(z_rotation(P))),P)
        self.assertEqual({tuple((u-v) % 1 for u,v in zip(w,P, strict=False))
                          for w in (P,z_rotation(P),z_rotation(z_rotation(P)))},
                         {(0,0)})
