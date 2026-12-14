"""Flavor character on the cross residue, in an aligned three-point sewing."""

import unittest
from itertools import product

from sympy import Matrix, eye
from sympy import Rational as R

from test_mixed_six_a24_cusp import G
from test_mixed_six_a24_phi6_complement import atlas, coordinates
from test_mixed_six_a24_phi6_elliptic_fi import census, marked_fibers
from test_mixed_six_a24_phi6_elliptic_full_periods import affine_test_data, integer_matrix
from test_mixed_six_a24_phi6_elliptic_intermediates import integral_lifts
from test_mixed_six_a24_phi6_elliptic_light import colored_mass_rows, residual
from test_mixed_six_a24_phi6_elliptic_marked_mesons import add, diagonal_charges


class TestA24EllipticFlavorInterference(unittest.TestCase):
    def test_move_the_fixed_plane_charge_between_meson_legs(self):
        g, lattice, f, _, p2, pl, _, _, periods, _, _, _, e2, _, l2, _ = affine_test_data()
        mom = {q: Matrix(p) for p, (q, o, h, m) in census(1).items()
               if o == m == 1 and h == 0}
        _, left, right, _ = colored_mass_rows()
        by_flavor = {}
        for ell, rr in product(left, right):
            x = residual(ell[1])[0]
            if x and diagonal_charges(add(ell, rr)) == (0, -11, 0):
                self.assertNotIn(x, by_flavor)
                by_flavor[x] = mom[ell[1]], mom[rr[1]]
        self.assertEqual(set(by_flavor), {-1, 1})
        a, b = by_flavor[-1]
        aa, bb = by_flavor[1]
        delta = bb-b
        self.assertEqual(a+b, aa+bb)
        self.assertEqual(f*delta, delta)
        self.assertEqual(pl*delta, delta)
        self.assertTrue(integer_matrix(delta.T*G*atlas(f, lattice)))
        self.assertTrue(integer_matrix(coordinates(lattice, 2*delta)))
        self.assertFalse(integer_matrix(coordinates(lattice, delta)))
        self.assertTrue(integer_matrix(delta.T*G*l2))

        q = p2*marked_fibers()[1]
        s = g**-1
        identity = eye(g.rows)
        for j in (-1, 1):
            # Direct ordering Q(0), S(1), A(infinity), with the S lift zero.
            ell_a = integral_lifts(lattice, p2, j*q)
            t_a = (identity-s**3)*ell_a
            t_q = -s**3*t_a
            self.assertEqual(e2*t_q, 2*j*q)
            t_4 = -s**-2*t_q
            t_2 = -s*t_4
            ell_b = integral_lifts(lattice, identity-s, t_2)
            self.assertEqual((identity-s)*ell_b, t_2)
            self.assertEqual(p2*ell_b, -j*q)
            self.assertEqual((delta.T*G*ell_b)[0] % 1, R(1, 2))
            self.assertEqual(f*t_a, Matrix.zeros(g.rows, 1))
            self.assertEqual(f*t_q, Matrix.zeros(g.rows, 1))
            self.assertEqual(f*t_4, Matrix.zeros(g.rows, 1))
            self.assertEqual(f*t_2, Matrix.zeros(g.rows, 1))
            # All first-triangle allowed period changes and lift ambiguities
            # preserve the character. The diagonal sew has zero offset.
            self.assertEqual((identity-s)*l2, -s*periods)
            self.assertTrue(integer_matrix(delta.T*G*ell_b.row_join(l2)+
                                           Matrix([[R(1, 2)]+[0]*periods.cols])))
