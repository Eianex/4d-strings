"""Exact toral test for a massive progenitor of an alternative A24 cubic."""
import unittest
from collections import Counter

from sympy import Matrix, diag, eye
from sympy import Rational as R

from test_mixed_six_a24_cusp import kernel
from test_mixed_six_a24_one_cycle_discs import BUDGET, G, chargevec, fiber, signvec, triples
from test_mixed_six_a24_one_cycle_fi import ch, neutral_cubic, spin_label
from test_mixed_six_a24_one_cycle_gap import data
from test_mixed_six_a24_one_cycle_locus import F, fixed_norm, label, orbit, right_twist
from test_mixed_six_a24_one_cycle_yukawa import SHIFT
from test_mixed_six_a24_projected_index import V_R, dot
from test_mixed_six_a24_toral_yukawa import WA, WD, fermions

P = (0, -10, -20, 30, -40, 10) + (0,)*11 + (50, -20, -10, 10, -10, 10, -20, 20)
A = (0, -30, 0, 30, 60, -30) + (0,)*11 + (-30, 0) + (0,)*6
RIGHT = ((0, -2, 2, 0, -1, -2, 3), (0, 2, -2, 0, 4, 2, 0), (0, 0, 0, 0, -3, 0, -3))
SPIN = ((F(-1, 2), F(1, 3), F(1, 6), F(0)),
        (F(-1, 2), F(1, 6), F(-1, 6), F(1, 2)),
        (F(-1, 2), F(0), F(1, 2), F(0)))


def opposing(p, a):
    return tuple(-x-y for x, y in zip(p, a, strict=False))


class TestOneCycleAltYukawa(unittest.TestCase):
    def test_exact_exponentials_spin_phase_and_left_projection(self):
        q = opposing(P, A)
        rs = [tuple(F(x, 6) for x in r) for r in RIGHT]
        self.assertIn((rs[0], SPIN[0]), spin_label(1, P))
        self.assertIn((rs[2], SPIN[2]), spin_label(3, A))
        self.assertIn(SPIN[1], fermions(-2))
        self.assertTrue(neutral_cubic(*zip((P, q, A), rs, SPIN, strict=False)))
        self.assertEqual((F(dot(q, SHIFT), 360)-dot(rs[1], WA+WD)-dot(SPIN[1], V_R)) % 1, 0)
        # q_L,q_R are the negative sum of two known allowed momenta.
        # The resulting coset is g^(-2) since 6(V,W) belongs to Gamma.
        self.assertEqual(F(dot(q, q), 7200), F(7, 6))
        self.assertEqual((dot(rs[1], rs[1])+dot(SPIN[1], SPIN[1]))/2, F(2, 3))
        self.assertEqual(dot(rs[1], rs[1])/2-right_twist(2), F(1, 6))
        self.assertEqual(label(P, 1), (F(1, 6), 0))
        self.assertEqual(Counter(label(t, 2) for t in orbit(q, 2)),
                         {(F(1, 3), F(2, 3)): 2, (F(2, 3), 0): 2})

    def test_zero_coordinate_in_row_but_not_in_annihilator(self):
        ar = tuple(F(x, 6) for x in RIGHT[2])
        o = tuple(orbit(A, 3))
        self.assertEqual(Counter(label(t, 3) for t in o),
                         {(F(1, 2), F(1, 3)): 6, (0, F(4, 3)): 3})
        phys = [p for p in o if (ar, SPIN[2]) in spin_label(3, p)]
        self.assertEqual(len(phys), 3)
        blocked = [p for p in phys if all(label(t, 2) != (F(1, 3), F(2, 3))
                                          for t in orbit(opposing(P, p), 2))]
        self.assertEqual([p[:6] for p in blocked], [(0, -30, 60, -30, 0, 30)])
        self.assertTrue(all(dot(opposing(P, p), opposing(P, p)) == 8400 for p in phys))
        # Equal |Fourier| squares give diagonal 1/3 on the rank-one
        # rejected grade-zero space in this three-dimensional orbit.
        self.assertEqual(F(len(phys) * 3, len(o)), 1)

    def test_possible_sign_lines_and_boost_norms(self):
        q = opposing(P, A)
        self.assertIn((ch(P), ch(q), ch(A)), triples())
        v, lb = fiber(2, ch(q))
        self.assertEqual(v, (0, R(1, 3), 0))
        # Pre-boost sign norm (left,right)=(2/3,1/3) limits the
        # affine-fiber representatives to x=+-1/3,u=+-1/3,v=0.
        self.assertEqual(6*R(1, 3)**2, R(2, 3))
        for u in (-R(1, 3), R(1, 3)):
            w = (R(1, 3), u, 0)
            self.assertTrue(all(z.q == 1 for z in lb.inv()*(Matrix(w)-Matrix(v))))
            z = signvec(w)
            bn = (z.T*G*z)[0]
            self.assertEqual(bn, BUDGET[2]-fixed_norm(ch(q)))
            self.assertEqual(6*w[0]**2/bn, 2)
        self.assertEqual(F(7, 6)-F(1, 6), 1)
        self.assertEqual(F(2, 3)-F(1, 6), F(1, 2))


    def test_left_cube_identifies_the_two_sign_orientations(self):
        g, lattice, _, _, _ = data()
        h = diag(g[:25, :25]**3, eye(7))
        self.assertEqual(h.T*G*h, G)
        self.assertEqual(h*g, g*h)
        u = (lattice.T*lattice).inv()*lattice.T*h*lattice
        self.assertEqual(lattice*u, h*lattice)
        self.assertTrue(all(x.q == 1 for x in u))
        self.assertEqual(h*signvec((R(1, 3), R(1, 3), 0)),
                         -signvec((R(1, 3), -R(1, 3), 0)))


    def test_paired_triality_preserves_glue_and_all_fixed_lift_phases(self):
        g, lattice, _, _, _ = data()
        pairs = ((19, 20), (21, 22), (24, 23))
        left = eye(25)
        for i, pp in enumerate(pairs):
            for j, k in zip(pp, pairs[(i+1) % 3], strict=False):
                left[j, j] = 0
                left[k, j] = 1
        a, b = (signvec(w)[25:, :] for w in ((0, 1, 0), (0, 0, 1)))
        right = eye(7) + (-3*a/2-3*b/2)*a.T/3 + (a/2-3*b/2)*b.T
        t = diag(left, right)
        self.assertEqual(t*g, g*t)
        self.assertEqual(t**3, eye(32))
        self.assertEqual(t.T*G*t, G)
        u = (lattice.T*lattice).inv()*lattice.T*t*lattice
        self.assertEqual(lattice*u, t*lattice)
        self.assertTrue(all(x.q == 1 for x in u))
        fixed = lattice*kernel((g-eye(32))*lattice)
        v = Matrix(SHIFT + (0,)*7)/6
        self.assertTrue(all(x.q == 1 for x in v.T*(t-eye(32))*fixed))
        q0 = ch(opposing(P, A))
        q_ex = {q[12:] for _, q, _ in triples() if q[0] == 0}

        def charge(w):
            z = tuple(60*x for x in w[:25])
            return ch(z)

        v0 = chargevec(Matrix(q0))
        self.assertEqual({charge(t**j*v0)[12:] for j in range(3)}, q_ex)
        w0 = signvec((R(1, 3), R(1, 3), 0))
        self.assertEqual(tuple(tuple((t**j*w0)[k] for k in (0, 28, 31)) for j in range(3)),
                         ((R(1, 3), R(1, 3), 0),
                          (R(1, 3), -R(1, 6), -R(1, 2)),
                          (R(1, 3), -R(1, 6), R(1, 2))))


if __name__ == "__main__":
    unittest.main()
