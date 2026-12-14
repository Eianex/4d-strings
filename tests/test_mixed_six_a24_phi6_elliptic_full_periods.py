"""Full even-representative period arithmetic for the ground-state exchange."""

import unittest
from itertools import product

from sympy import Matrix, diag, eye
from sympy import Rational as R

from test_mixed_six_a24_cusp import G, ibasis
from test_mixed_six_a24_phi2_duality import frames
from test_mixed_six_a24_phi6_chiral_graph import average
from test_mixed_six_a24_phi6_complement import atlas, cartan, coordinates, gram, smith
from test_mixed_six_a24_phi6_elliptic_doubled_theta import doubled_control
from test_mixed_six_a24_phi6_elliptic_fi import SHIFT, census, chiral, marked_fibers
from test_mixed_six_a24_phi6_elliptic_intermediates import integral_lifts
from test_mixed_six_a24_phi6_elliptic_light import colored_mass_rows, residual
from test_mixed_six_a24_phi6_elliptic_marked_mesons import add, diagonal_charges


def integer_matrix(m):
    return all(a.q == 1 for a in m)


def affine_test_data():
    g, lattice, f, pl, pr, (_, r3, n) = chiral()
    _, _, _, _, p2, p3, _ = cartan(1)
    _, m, *_ = doubled_control()
    # Use the simple A2 basis: the signs are Euclidean here, unlike the Narain form.
    right = atlas(r3, lattice)*Matrix([[1, 0], [-1, 1]])
    t = m.row_join(right)
    p = p3+n
    kproj = average(g, 2)
    k = atlas(kproj, lattice)
    kk = coordinates(k, kproj*lattice)
    hk = gram(k)
    e = G*(pl-pr)
    s = g**-1
    even_lifts = []
    for monodromy, image in ((s, -s*t), (g**2, t)):
        ell = integral_lifts(lattice, eye(g.rows)-monodromy, image)
        ell -= 3*kproj*ell
        even_lifts.append(ell)
    return g, lattice, f, p, p2, pl, pr, right, t, k, hk, kk, kproj, e, *even_lifts


class TestA24EllipticFullPeriods(unittest.TestCase):
    def test_saturated_period_lattice_and_B_gauge(self):
        g, lattice, f, p, _, _, _, _, t, k, hk, kk, kproj, e, l2, l4 = affine_test_data()
        self.assertEqual(abs(coordinates(atlas(p, lattice), t).det()), 1)
        self.assertEqual(smith(gram(t)), (6, [3, 3, 3]))
        self.assertEqual(abs(coordinates(lattice, t.row_join(k)).det()), 27)
        self.assertTrue(integer_matrix(3*kk))
        self.assertEqual(t.T*e*t, diag(*([Matrix([[2, -1], [-1, 2]])]*2),
                                         Matrix([[2, 1], [1, 2]])))
        u = coordinates(lattice, g*lattice)
        h = gram(lattice)
        ek = Matrix(hk.rows, hk.cols,
                    lambda i, j: hk[i, j] if i < j else (-hk[i, j] if j < i else 0))
        b = (h*(u**2-u**-2)+9*kk.T*ek*kk)/2
        self.assertEqual(b.T, -b)
        self.assertTrue(integer_matrix(b-h/2))
        gauge = u.T*b*u-b
        self.assertTrue(integer_matrix(gauge))
        self.assertEqual(gauge*coordinates(lattice, t), Matrix.zeros(lattice.cols, t.cols))
        self.assertEqual((u**2).T*b*u**2, b)
        self.assertTrue(integer_matrix(coordinates(lattice, l2)))
        self.assertTrue(integer_matrix(coordinates(lattice, l4)))
        self.assertEqual((eye(g.rows)-g**-1)*l2, -g**-1*t)
        self.assertEqual((eye(g.rows)-g**2)*l4, t)
        self.assertEqual(kproj*l2, f*l2)
        for ell in (l2, l4):
            self.assertTrue(integer_matrix(3*coordinates(k, kproj*ell)/2))

    def test_even_lifts_and_full_period_characters(self):
        g, lattice, f, _, p2, pl, pr, right, t, k, hk, kk, kproj, e, l2, l4 = affine_test_data()
        u = coordinates(lattice, g*lattice)
        h = gram(lattice)
        ek = Matrix(hk.rows, hk.cols,
                    lambda i, j: hk[i, j] if i < j else (-hk[i, j] if j < i else 0))
        # Work mod 2 on K: odd-index gluing lets these coordinates extend to Gamma.
        gk = coordinates(k, g*k)
        ak = (gk.T*ek*gk-ek)/2
        self.assertTrue(integer_matrix(ak))
        # For an even K lift all quadratic B-gauge phases vanish, including the square.
        for ell in (l2, l4, g*l4):
            self.assertTrue(integer_matrix(3*coordinates(k, kproj*ell)/2))
        self.assertEqual((u**2).T*h*u**2, h)
        f_lat = atlas(f, lattice)
        p0, q0, _ = marked_fibers()
        b_cartan = (frames()[3]+frames()[4])[:, 1]
        sf = f*(-Matrix(SHIFT+(0,)*7)/6-b_cartan/12)
        self.assertTrue(integer_matrix((p0-sf).T*G*f_lat))
        k_phase = (q0-2*sf).T*G*k
        self.assertEqual(tuple(a % 1 for a in k_phase),
                         tuple((hk*gk)[i, i]/2 % 1 for i in range(k.cols)))

        def qak(idx):
            return sum(ak[i, j]*idx[i]*idx[j] for i in range(ak.rows)
                       for j in range(i+1, ak.cols))

        cf = coordinates(k, f_lat)
        fixed_gauge = Matrix([qak(cf[:, i]) % 2 for i in range(cf.cols)])/2
        df = sf-f_lat*gram(f_lat).inv()*fixed_gauge
        # The linear part of the affine lift has shifted; the full action on F is unchanged.
        self.assertTrue(integer_matrix((df-sf).T*G*f_lat+fixed_gauge.T))

        _, left, right_rows, _ = colored_mass_rows()
        momenta = {q: Matrix(p) for p, (q, orb, n, mult) in census(1).items()
                   if orb == mult == 1 and n == 0}
        r2 = pr*p2
        sign_l = atlas(pl*p2, lattice)*Matrix([[1, 2], [-513, -1025]])
        sign_r = atlas(r2, lattice)*Matrix([[1, 0], [261, 1]])
        c = sign_l.row_join(sign_r)
        expected = (R(1, 3),)*4+(R(2, 3), R(1, 3))
        checked = 0
        for ell, rr in product(left, right_rows):
            if residual(ell[1])[0] and diagonal_charges(add(ell, rr)) == (0, -11, 0):
                p1, p2_in = momenta[ell[1]], momenta[rr[1]]
                total = f*(p1+p2_in)
                for i, j in product((-1, 1), repeat=2):
                    p4 = -total-c*Matrix([R(i, 6), R(j, 4), R(j, 4), R(-i, 6)])
                    self.assertTrue(integer_matrix(coordinates(
                        ibasis(kproj*lattice), p4+q0)))
                    for shift in (sf, df):
                        period_phase = (p2_in-shift).T*G*l2+(p4+2*shift).T*G*l4
                        self.assertEqual(tuple(v % 1 for v in period_phase), expected)
                    checked += 1
        self.assertEqual(checked, 8)
        switched = t.T*G*(g**2-g**-2)*(eye(g.rows)+g)*t/2
        sign = t.T*e*t
        self.assertEqual((switched+switched.T)/2,
                         3*diag(*([Matrix([[2, -1], [-1, 2]])]*2),
                                 -Matrix([[2, 1], [1, 2]]))/4)
        self.assertEqual(sign, t.T*G*(pl-pr)*t)
