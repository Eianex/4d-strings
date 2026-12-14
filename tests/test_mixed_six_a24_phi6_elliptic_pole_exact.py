"""Pure-sign coherent cross winding and the nontorsion PCO phase."""

import unittest
from itertools import product

from sympy import I, Matrix, eye, simplify, sqrt
from sympy import Rational as R

from test_mixed_six_a24_cusp import G
from test_mixed_six_a24_phi6_complement import atlas, coordinates, gram
from test_mixed_six_a24_phi6_elliptic_fi import census, marked_fibers
from test_mixed_six_a24_phi6_elliptic_full_periods import affine_test_data, integer_matrix
from test_mixed_six_a24_phi6_elliptic_intermediates import integral_lifts
from test_mixed_six_a24_phi6_elliptic_light import colored_mass_rows, residual
from test_mixed_six_a24_phi6_elliptic_marked_mesons import add, diagonal_charges


class TestA24ExactEllipticPole(unittest.TestCase):
    def test_pure_sign_crossing_leaves_the_moving_period_sums_unchanged(self):
        g, lattice, f, _, p2, pl, pr, _, _, k, hk, _, e2, _, l2, l4 = affine_test_data()
        ident = eye(g.rows)
        s = g**-1
        left = atlas(p2*pl, lattice)*Matrix([[1, 2], [-513, -1025]])
        right = atlas(p2*pr, lattice)*Matrix([[1, 0], [261, 1]])
        d = (left[:, 0]-right[:, 1])/3
        self.assertTrue(integer_matrix(coordinates(lattice, d)))
        self.assertEqual(gram(d)[0], 0)
        self.assertEqual(f*d, Matrix.zeros(g.rows, 1))
        ell_a = integral_lifts(lattice, p2+ident-e2, d/2)
        self.assertEqual(e2*ell_a, ell_a)
        t_a = (ident-s**3)*ell_a
        self.assertEqual(t_a, d)
        t_q = -s**3*t_a
        self.assertEqual(t_q, d)
        t_4 = -s**-2*t_q
        ell_b = integral_lifts(lattice, ident-s, -s*t_4)
        self.assertEqual(e2*ell_b, ell_b)

        n = (ident-g**3)*(ident-e2)/2
        nn = atlas(n, lattice)*Matrix([[0, 1], [1, -12608]])
        lq = integral_lifts(lattice, ident-s**2, -s**3*nn)
        la = integral_lifts(lattice, ident-s**3, nn)
        lq -= 3*e2*lq
        la -= 3*e2*la
        self.assertTrue(integer_matrix(d.T*G*l4/2))
        self.assertTrue(integer_matrix(d.T*G*lq/2))
        sk = Matrix(hk.rows, hk.cols,
                    lambda i, j: hk[i, j] if i < j else (-hk[i, j] if j < i else 0))
        bk = 9*sk/2
        turn = coordinates(k, g*k)
        seam = turn.T*bk*turn-bk

        def kcoords(v):
            return coordinates(k, e2*v)

        for lifts in (l2, l4, lq, la):
            self.assertTrue(integer_matrix(3*kcoords(lifts)/2))
            self.assertTrue(integer_matrix(kcoords(d).T*bk*kcoords(lifts)))
        for b, lifts in ((ell_b, l2), (ell_a, la)):
            self.assertTrue(integer_matrix(kcoords(b).T*seam*kcoords(lifts)))

        base = left.row_join(right)
        q = p2*marked_fibers()[1]
        for extra in (0*q, 2*q):
            t_plus = base*Matrix([R(1, 6), R(1, 4), R(1, 4), R(-1, 6)])-extra
            t_minus = t_plus-d
            self.assertEqual(((t_plus+t_minus).T*G*d)[0], 0)
            for vec, sign in ((t_plus, 1), (t_minus, -1)):
                rr = coordinates(right, pr*vec)
                comp = 2*rr[0]+I*sqrt(6)*rr[1]
                self.assertEqual(comp, R(1, 2)-I*sign/sqrt(6))

        ratio = (R(1, 2)+I/sqrt(6))/(R(1, 2)-I/sqrt(6))
        self.assertEqual(simplify(ratio+1/ratio), R(2, 5))

    def test_exact_pole_groups_from_the_flavor_character(self):
        g, lattice, f, _, p2, pl, pr, _, _, _, _, _, e2, _, l2, _ = affine_test_data()
        mom = {q: Matrix(p) for p, (q, o, h, m) in census(1).items()
               if o == m == 1 and h == 0}
        _, left, right, _ = colored_mass_rows()
        by_flavor = {residual(a[1])[0]: mom[b[1]] for a, b in product(left, right)
                     if residual(a[1])[0] and diagonal_charges(add(a, b)) == (0, -11, 0)}
        self.assertEqual(set(by_flavor), {-1, 1})
        delta = by_flavor[1]-by_flavor[-1]
        left_axes = atlas(p2*pl, lattice)*Matrix([[1, 2], [-513, -1025]])
        right_axes = atlas(p2*pr, lattice)*Matrix([[1, 0], [261, 1]])
        d = (left_axes[:, 0]-right_axes[:, 1])/3
        w = 2*p2*marked_fibers()[1]
        self.assertEqual(f*delta, delta)
        self.assertTrue(integer_matrix(delta.T*G*l2))
        self.assertTrue(integer_matrix(delta.T*G*atlas(f, lattice)))
        s = g**-1
        identity = eye(g.rows)
        for fixed, phase in ((d, R(1, 2)), (w, R(1, 2)), (d+w, 0)):
            ea = integral_lifts(lattice, p2, fixed/2)
            ta = (identity-s**3)*ea
            tq = -s**3*ta
            eb = integral_lifts(lattice, identity-s, s**-1*tq)
            self.assertEqual(e2*tq, fixed)
            self.assertEqual((delta.T*G*eb)[0]%1, phase)
