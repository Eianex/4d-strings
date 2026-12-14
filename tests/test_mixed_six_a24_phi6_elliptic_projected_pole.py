"""Characters and kinematic isolation of the projected ground-exchange pole."""

import unittest
from itertools import product

from sympy import Matrix, eye, sqrt
from sympy import Rational as R

from test_mixed_six_a24_cusp import G
from test_mixed_six_a24_phi2_duality import frames
from test_mixed_six_a24_phi6_chiral_graph import average
from test_mixed_six_a24_phi6_complement import atlas, cartan, coordinates, gram
from test_mixed_six_a24_phi6_elliptic_fi import (
    SHIFT,
    SUPPORT,
    census,
    chiral,
    fermions,
    marked_fibers,
)
from test_mixed_six_a24_phi6_elliptic_full_periods import integer_matrix
from test_mixed_six_a24_phi6_elliptic_intermediates import integral_lifts


class TestA24EllipticProjectedPole(unittest.TestCase):
    def test_second_triangle_even_lifts_and_character(self):
        g, lattice, f, _, _, (r2, _, n) = chiral()
        _, _, _, _, p2, _, _ = cartan(1)
        s = g**-1
        e2 = average(g, 2)
        k = atlas(e2, lattice)
        nn = atlas(n, lattice)*Matrix([[0, 1], [1, -12608]])
        self.assertEqual(-gram(nn), Matrix([[4, -2], [-2, 4]]))
        lq = integral_lifts(lattice, eye(g.rows)-s**2, s**-1*nn)
        la = integral_lifts(lattice, eye(g.rows)-s**3, nn)
        lq -= 3*e2*lq
        la -= 3*e2*la
        self.assertEqual(e2*la, f*la)
        self.assertEqual((eye(g.rows)-s**2)*lq, s**-1*nn)
        self.assertEqual((eye(g.rows)-s**3)*la, nn)
        for ell in (lq, la):
            self.assertTrue(integer_matrix(coordinates(lattice, ell)))
            self.assertTrue(integer_matrix(3*coordinates(k, e2*ell)/2))

        b_cartan = (frames()[3]+frames()[4])[:, 1]
        sf = f*(-Matrix(SHIFT+(0,)*7)/6-b_cartan/12)
        hk = gram(k)
        ek = Matrix(hk.rows, hk.cols,
                    lambda i, j: hk[i, j] if i < j else (-hk[i, j] if j < i else 0))
        gk = coordinates(k, g*k)
        ak = (gk.T*ek*gk-ek)/2
        f_lat = atlas(f, lattice)
        cf = coordinates(k, f_lat)
        fixed_gauge = Matrix([sum(ak[i, j]*cf[i, u]*cf[j, u]
                              for i in range(ak.rows) for j in range(i+1, ak.cols)) % 2
                              for u in range(cf.cols)])/2
        df = sf-f_lat*gram(f_lat).inv()*fixed_gauge

        s6, = [Matrix(p) for p, (q, _, _, _) in census(1).items() if q == SUPPORT[-1]]
        _, _, a = marked_fibers()
        al = atlas(p2-r2, lattice)*Matrix([[1, 2], [-513, -1025]])
        ar = atlas(r2, lattice)*Matrix([[1, 0], [261, 1]])
        c = al.row_join(ar)
        for i, j in product((-1, 1), repeat=2):
            qprime = -f*(s6+a)+c*Matrix([R(i, 6), R(j, 4), R(j, 4), R(-i, 6)])
            for shift in (sf, df):
                phase = (qprime-2*shift).T*G*lq+(a-3*shift).T*G*la
                self.assertEqual(tuple(y % 1 for y in phase), (R(1, 2), R(1, 2)))
        t = coordinates(nn, s*nn)
        d = 2*t.inv()*(eye(2)-t**2).inv()
        ng = gram(nn)
        self.assertEqual((d-eye(2)).T*(-ng)*(d-eye(2)), -ng/3)
        bm = ng*(t**2-t**-2)*d/2
        self.assertEqual((bm+bm.T)/2, ng/2)

    def test_two_boosts_and_spin_picture_channel(self):
        slopes = {}
        for i, j in product((-1, 1), repeat=2):
            for family, a1, b0 in (("oscillator", R(j, 12), R(-j, 4)),
                                  ("ground", R(j, 4), R(j, 4))):
                p_a0, p_a1, p_b0 = sqrt(6)*R(i, 6), sqrt(12)*a1, 2*b0
                first = p_a1*p_b0
                second = p_a0*p_b0
                slopes[(family, i, j)] = (first, second)
        self.assertEqual(len(set(slopes.values())), 4)
        for i, j in product((-1, 1), repeat=2):
            self.assertEqual(slopes[("ground", i, j)], (sqrt(3)/4, i*j*sqrt(6)/12))
            self.assertEqual(slopes[("oscillator", i, j)], (-sqrt(3)/12, -i*j*sqrt(6)/12))
            for family in ("ground", "oscillator"):
                self.assertEqual(slopes[(family, i, j)], slopes[(family, -i, -j)])

        def spin(k):
            r, = [r for r in fermions(-k) if r[0] < 0]
            return Matrix(r[1:])

        def scalar(k):
            return spin(k)-Matrix([R(1, 2)]*3)

        pc = Matrix([0, 0, 1])
        first = spin(1)+scalar(1)+pc
        second = spin(3)+scalar(1)
        self.assertEqual(first, spin(2))
        self.assertEqual(second, -first)
        self.assertEqual(sum((-R(1, 2), 0)), -R(1, 2))
        self.assertEqual(sum((-R(1, 2), -1)), -R(3, 2))
        # Fixed, twist, spin and ghost weights (the picture -1/2 exchanged vertex).
        hl = R(23, 36)+R(11, 24)+R(1, 9)
        hr = R(5, 24)+R(2, 9)+(spin(2).dot(spin(2))+R(1, 2))/2+R(3, 8)
        self.assertEqual((hl, hr), (R(29, 24), R(29, 24)))
