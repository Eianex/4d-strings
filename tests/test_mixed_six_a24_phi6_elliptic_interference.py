"""Analytic magnitude constants and affine periods of the mixed mirror term."""

import unittest
from math import factorial

from sympy import I, Matrix, eye, simplify, sqrt
from sympy import Rational as R

from test_mixed_six_a24_cusp import ibasis, kernel
from test_mixed_six_a24_phi6_complement import atlas, coordinates, gram
from test_mixed_six_a24_phi6_elliptic_fi import marked_fibers
from test_mixed_six_a24_phi6_elliptic_full_periods import affine_test_data, integer_matrix
from test_mixed_six_a24_phi6_elliptic_intermediates import integral_lifts


class TestA24EllipticInterference(unittest.TestCase):
    def test_cm_coordinates_and_magnitude_constants(self):
        z = I/sqrt(3)
        tau = (1+z)/2
        rho = (1+3*z)/2
        self.assertEqual(simplify(1-1/rho-rho), 0)
        self.assertEqual(simplify(2-1/tau-rho), 0)
        self.assertEqual(simplify(3*tau-rho), 1)
        self.assertEqual(simplify(-1/z), 3*z)
        self.assertEqual(4*(1+3)//12, 1)
        self.assertEqual(6+3*6+8*27, 240)

        # |q_rho|=exp(-pi sqrt(3)) < 1/200 because pi sqrt(3) > 27/5.
        self.assertGreater(sum(R(27, 5)**k/factorial(k) for k in range(11)), 200)
        q_upper = R(1, 200)
        self.assertLess(504*2**6*q_upper**2/(1-R(3, 2)**6*q_upper), 1)
        # g3=(8 pi^6/27)E6, E6=24 sqrt(3)|eta|^12, and
        # g3^1/6=B/sqrt(3). Hence eta^4/B^2=1/(4 pi^2 sqrt(3)).
        g3_normalization = R(8, 27)*24*sqrt(3)
        self.assertEqual(simplify(3**-R(1, 1)/g3_normalization**R(1, 3)),
                         sqrt(3)/12)
        self.assertEqual(simplify(2**R(4, 3)*sqrt(R(1, 2)*2**-R(2, 3)/2)), 1)

    def test_mixed_period_classes_in_the_same_sewing_orientation(self):
        g, lattice, f, p, p2, _, _, _, periods, k, _, _, e2, _, l2, l4 = affine_test_data()
        s = g**-1
        identity = eye(g.rows)
        q = p2*marked_fibers()[1]
        w = 2*q
        w4 = integral_lifts(lattice, e2, w)
        self.assertEqual(e2*w4, w)
        self.assertFalse(integer_matrix(coordinates(k, w)))
        self.assertTrue(integer_matrix(coordinates(k, 3*w)))
        self.assertEqual(tuple(a % 1 for a in coordinates(periods, p*w4)),
                         (R(1, 3), R(2, 3), R(2, 3), R(1, 3), 0, 0))

        t2 = -s*w4
        ell2 = integral_lifts(lattice, identity-s, t2)
        self.assertEqual(f*t2, Matrix.zeros(g.rows, 1))
        self.assertEqual(t2+s*w4, Matrix.zeros(g.rows, 1))
        self.assertEqual(p2*ell2, q)
        # At fixed winding the homogeneous changes are the diagonal ones.
        self.assertEqual((identity-s)*l2, -s*periods)
        self.assertEqual((identity-s**-2)*l4, periods)
        self.assertEqual(p2*l2, Matrix.zeros(g.rows, periods.cols))

        # Canonical N projector from the basis used in the second triangle.
        # The right order-three spectator (last columns of the first period lattice)
        # is deliberately not included in N.
        n = (identity-g**3)*(identity-e2)/2
        self.assertEqual(n*n, n)
        nn = atlas(n, lattice)*Matrix([[0, 1], [1, -12608]])
        self.assertEqual(-gram(nn), Matrix([[4, -2], [-2, 4]]))
        ell_a = integral_lifts(lattice, p2, -q)
        ta = (identity-s**3)*ell_a
        tq = s**-1*ta
        ell_q = integral_lifts(lattice, identity-s**2, tq-w4)
        self.assertEqual(e2*tq, w)
        self.assertEqual(s*tq+s**3*ta, Matrix.zeros(g.rows, 1))
        self.assertEqual(p2*ell_a, -q)
        self.assertEqual((identity-s**2)*ell_q, tq-w4)
        self.assertEqual(tuple(a % 1 for a in coordinates(nn, n*ta)), (R(1, 3), R(2, 3)))
        second_periods = ibasis(2*n*lattice*kernel(p2*lattice))
        self.assertEqual(abs(coordinates(nn, second_periods).det()), 1)
        self.assertTrue(integer_matrix(coordinates(nn, second_periods)))
