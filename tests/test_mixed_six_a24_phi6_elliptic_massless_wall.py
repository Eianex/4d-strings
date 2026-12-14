"""Finite-distance enhancement and exclusion of crossed massless exchanges."""

import unittest
from itertools import product

from sympy import Matrix, sqrt
from sympy import Rational as R

from test_mixed_six_a24_cusp import G, ibasis, kernel
from test_mixed_six_a24_phi6_chiral_graph import average
from test_mixed_six_a24_phi6_complement import atlas, cartan, coordinates, gram
from test_mixed_six_a24_phi6_elliptic_fi import SUPPORT, census, chiral, fermions, marked_fibers
from test_mixed_six_a24_phi6_elliptic_light import colored_mass_rows, residual
from test_mixed_six_a24_phi6_elliptic_marked_mesons import add, diagonal_charges


def integer_matrix(m):
    return all(a.q == 1 for a in m)


class TestA24EllipticMasslessWall(unittest.TestCase):
    def test_spacelike_momenta_and_same_orbit_only_at_masslessness(self):
        g, lattice, f, pl, pr, (r2, _, _) = chiral()
        _, _, _, _, p2, _, _ = cartan(1)
        a = atlas(p2-r2, lattice)*Matrix([[1, 2], [-513, -1025]])
        b = atlas(r2, lattice)*Matrix([[1, 0], [261, 1]])
        c = a.row_join(b)
        e2 = average(g, 2)
        lat = ibasis(e2*lattice)
        moves = ibasis(p2*lattice*kernel(f*lattice))
        mk = coordinates(c, moves)
        self.assertTrue(all((u+v).q == 1 for u, v in zip(mk[0, :], mk[3, :], strict=True)))
        _, q0, aa = marked_fibers()
        q_sign = p2*q0
        self.assertEqual(tuple(coordinates(c, q_sign)), (0, R(1, 6), 0, 0))
        _, left, right, _ = colored_mass_rows()
        ps = {q: Matrix(p) for p, (q, o, n, mult) in census(1).items()
              if o == mult == 1 and n == 0}
        s6 = ps[SUPPORT[-1]]
        count = 0
        for ell, rr in product(left, right):
            if not residual(ell[1])[0] or diagonal_charges(add(ell, rr)) != (0, -11, 0):
                continue
            left_p, right_p = ps[ell[1]], ps[rr[1]]
            targets = [f*(u+v) for u, v in ((left_p, right_p), (left_p, s6), (right_p, s6))]
            self.assertEqual(targets[0]+f*(s6+aa), Matrix.zeros(32, 1))
            self.assertEqual([(t.T*G*t)[0]/2+R(1, 9) for t in targets],
                             [R(3, 4), 1, R(13, 12)])
            for i, j in product((-1, 1), repeat=2):
                t = c*Matrix([R(i, 6), R(j, 4), R(j, 4), R(-i, 6)])
                self.assertEqual(g*t, -t)
                pl2 = (t.T*G*pl*t)[0]
                pr2 = -(t.T*G*pr*t)[0]
                self.assertEqual((pl2, pr2, pl2-pr2), (R(11, 12), R(5, 12), R(1, 2)))
                self.assertLess(sqrt(pr2/pl2), 1)
                # The massive channel differs from the original marked Q.
                self.assertEqual(gram(q_sign.row_join(t)).det(), -R(1, 12))
                t_osc = c*Matrix([R(i, 6), R(-j, 12), R(j, 4), R(-i, 6)])
                self.assertEqual(t-t_osc, 2*j*q_sign)
                t_coords = coordinates(c, t)
                self.assertTrue((t_coords[0]+t_coords[3]).q == 1)
                # For LR at the wall 3/4+lambda^2/4+N_L=1. The
                # smallest positive N_L is 1/3, hence only lambda=+/-1.
                self.assertGreater(R(3, 4)+R(1, 3), 1)
                for sg in (-1, 1):
                    self.assertTrue(integer_matrix(coordinates(lat, targets[0]+sg*t-q0)))
                # LS can only have lambda=0; RS cannot reach left weight one at all.
                self.assertFalse(integer_matrix(coordinates(lat, targets[1]-q0)))
                count += 1
        self.assertEqual(count, 8)

    def test_two_left_handed_cubics_on_the_wall(self):
        def spin(k):
            state, = [r for r in fermions(-k) if r[0] < 0]
            return Matrix(state[1:])

        scalar = spin(1)-Matrix([R(1, 2)]*3)
        self.assertEqual(spin(1)+scalar+spin(4), Matrix.zeros(3, 1))
        self.assertEqual(spin(3)+scalar+spin(2), Matrix.zeros(3, 1))
