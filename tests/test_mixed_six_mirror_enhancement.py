"""Exact checks for the shifted A2 zero-mode and its modular blocks."""

import unittest
from fractions import Fraction as Q
from itertools import product
from math import gcd

from test_mixed_six_mirror_free_winding import P, dot, metric, z_rotation


def add(v, w):
    return tuple(a + b for a, b in zip(v, w, strict=False))


def scale(a, v):
    return tuple(a * b for b in v)


def sub(v, w):
    return add(v, scale(-1, w))


def j(w):
    return w[1], -w[0]


def w_dual(n):
    return -n[0] - n[1], n[0]


def pair(v, vprime):
    w, n = v
    wprime, nprime = vprime
    return dot(w, nprime) + dot(wprime, n)


def rotate(v):
    w, n = v
    return z_rotation(w), w_dual(n)


class TestMirrorEnhancement(unittest.TestCase):
    def test_pure_left_weight_implies_integral_roots(self):
        # Three winding cosets of the explicit point and a point of radius
        # squared alpha'/7. The proof in the note does not assume this bound.
        for u, v, n in [(2, 1, (0, 1)), (-1, 1, (-1, 0)),
                        (-1, -2, (1, -1)), (5, 1, (0, 1))]:
            w = Q(u, 3), Q(v, 3)
            m = (u*u-u*v+v*v)//3
            kappa = Q(1, m)
            beta = (n[0]-kappa*metric(w)[0])/w[1]
            self.assertEqual(n, add(scale(kappa, metric(w)), scale(beta, j(w))))
            s = (w, n)
            ws, ns = rotate(s)
            e1 = sub(w, ws), sub(n, ns)
            e2 = rotate(e1)
            self.assertTrue(all(Q(x).denominator == 1 for e in (e1,e2) for v in e for x in v))
            self.assertEqual(tuple(tuple(pair(x,y) for y in (e1,e2)) for x in (e1,e2)),
                             ((2,-1),(-1,2)))
            self.assertEqual(tuple(pair(s,x) for x in (e1,e2)), (1,0))
            self.assertEqual(tuple(x % 1 for x in (dot(e1[1],P),dot(e2[1],P))), (0,0))
            # Independently enumerate the pure right root shell, in winding
            # coordinates. The bound is ample here because h_R=kappa*N(w).
            right = []
            for wr in product(range(-6,7), repeat=2):
                if kappa*dot(wr, metric(wr)) != 1:
                    continue
                nr = sub(scale(beta,j(wr)), scale(kappa,metric(wr)))
                if all(Q(x).denominator == 1 for x in nr):
                    right.append((wr,nr))
            self.assertEqual(len(right), 6)
            self.assertTrue(all(pair(e,f) == 0 for e in (e1,e2) for f in right))

    def test_module_labels_and_lift_for_all_three_twists(self):
        # Direct inverse lattice map at the point used in the cubic.
        for a,l in product(range(3), repeat=2):  # noqa: E741
            for m1,m2,m3,m4 in product(range(-1,2), repeat=4):
                x_l = add((m1,m2), scale((l+a)%3,P))
                x_r = add((m3,m4), scale(l,P))
                w = sub(x_l,x_r)
                n = sub(scale(2,metric(x_l)), add(metric(w),scale(Q(3,2),j(w))))
                self.assertTrue(all(x.denominator == 1 for x in sub(w,scale(a,P))))
                self.assertTrue(all(x.denominator == 1 for x in n))
                self.assertEqual(dot(n,P) % 1, Q((2*l+a)%3,3))
                self.assertEqual((dot(x_l,metric(x_l))-dot(x_r,metric(x_r)))%1,
                                 Q((2*a*l+a*a)%3,3))

    def test_finite_fourier_covariance_and_gauged_glue(self):
        # Keep distinct module labels even when unflavoured characters
        # for opposite weights coincide. Store coefficients in Z[omega].
        for a,b,i,j_ in product(range(3), repeat=4):
            exponents = [(b*(2*l+a)+(l+a)*i-l*j_)%3 for l in range(3)]  # noqa: E741
            coeffs = [exponents.count(k) for k in range(3)]
            expected = [0,0,0]
            if (i-j_)%3 == b:
                expected[(-a*(2*j_+b))%3] = 3
            diff = [u-v for u,v in zip(coeffs,expected, strict=False)]
            self.assertEqual(diff, [diff[0]]*3)  # 1+omega+omega^2 = 0
        projected = {((l+a)%3,l) for a,l in product(range(3), repeat=2)  # noqa: E741
                     if (2*l+a)%3 == 0}
        self.assertEqual(projected, {(0,0),(1,2),(2,1)})

    def test_integer_pair_and_general_radius_formula(self):
        for u,v in product(range(-10,11), repeat=2):
            if (u%3,v%3) != (2,1) or gcd(u,v) != 1:
                continue
            n = next((x,(1-u*x)//v) for x in range(abs(v))
                     if (1-u*x)%v == 0)
            w = Q(u,3),Q(v,3)
            kappa = 1/(3*dot(w,metric(w)))
            beta = (n[0]-kappa*metric(w)[0])/w[1]
            self.assertLessEqual(kappa,1)
            self.assertEqual(n,add(scale(kappa,metric(w)),scale(beta,j(w))))
            self.assertEqual(dot(w,n),Q(1,3))
            self.assertEqual(add(n,scale(3,j(w))),add(scale(kappa,metric(w)),scale(beta+3,j(w))))
