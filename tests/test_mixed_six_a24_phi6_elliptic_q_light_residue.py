"""The paired Q-light channel: common Gram basis and oscillator period sums."""

import unittest
from itertools import product

import mpmath as mp
from sympy import Matrix, eye
from sympy import Rational as R

from test_mixed_six_a24_cusp import G
from test_mixed_six_a24_phi6_chiral_graph import average
from test_mixed_six_a24_phi6_complement import atlas, cartan, coordinates, gram
from test_mixed_six_a24_phi6_elliptic_doubled_theta import doubled_control
from test_mixed_six_a24_phi6_elliptic_fi import chiral, marked_fibers
from test_mixed_six_a24_phi6_elliptic_full_periods import affine_test_data
from test_mixed_six_a24_phi6_elliptic_intermediates import integral_lifts


def norm(a, b):
    return a*a+b*b-a*b


def theta(signed_q, u, v, moment=0):
    return mp.fsum(signed_q**norm(a, b)*mp.cospi(2*(u*a+v*b))*norm(a, b)**moment
                   for a, b in product(range(-18, 19), repeat=2))


class TestA24EllipticQLightResidue(unittest.TestCase):
    def test_paired_character_changes_in_the_same_gram_basis(self):
        g, lattice, _, _, _, (_, _, n) = chiral()
        _, _, _, _, p2, _, _ = cartan(1)
        _, q, a = marked_fibers()
        *_, l4 = affine_test_data()
        self.assertEqual(tuple(x % 1 for x in 2*(p2*q).T*G*l4),
                         (R(2, 3), R(2, 3), R(1, 3), R(1, 3), 0, 0))

        # Invert no axes without also changing the quadratic form!
        # These columns are exactly those of test_..._projected_pole.py.
        nn = atlas(n, lattice)*Matrix([[0, 1], [1, -12608]])
        self.assertEqual(-gram(nn), Matrix([[4, -2], [-2, 4]]))
        s = g**-1
        eq = integral_lifts(lattice, eye(g.rows)-s**2, s**-1*nn)
        eq -= 3*average(g, 2)*eq
        change = -2*(p2*q).T*G*eq
        self.assertEqual(tuple(x % 1 for x in change), (R(2, 3), R(2, 3)))
        for j in (-1, 1):
            self.assertEqual(tuple((R(1, 2)+j*x) % 1 for x in change),
                             (R(1, 2)-j*R(1, 3),)*2)

        _, m, x, right_six, _, e, _, _ = doubled_control()
        px = coordinates(m, x*m)
        weighted = e*px
        self.assertEqual(weighted[:2, :2], e[:2, :2]/2)
        self.assertEqual(weighted[2:, 2:], e[2:, 2:]/2)
        # No order-three left/right boost preserving the marked A momentum
        # can split this comparison: A has a nonzero left X vector.
        self.assertEqual((a.T*G*x*a)[0], R(1, 3))
        self.assertEqual(x*q, Matrix.zeros(g.rows, 1))
        self.assertEqual(right_six*a, Matrix.zeros(g.rows, 1))

    def test_shell_bounds_and_corrected_magnitude_diagnostic(self):
        # The paired second triangle has equal-sign fractions, not opposite-sign ones.
        shell = [(a, b) for a, b in product(range(-1, 2), repeat=2) if norm(a, b) == 1]
        sixth_cos = (R(1), R(1, 2), -R(1, 2), -R(1), -R(1, 2), R(1, 2))
        sums = [sum(sixth_cos[(a*u+b*v) % 6] for a, b in shell)
                for u, v in ((1, 1), (1, -1), (3, 3))]
        self.assertEqual(sums, [1, 4, -2])
        # |Q c_Q (-q)^Q| at max-norm radius r>=2 is bounded by
        # 6 r (r+1) q^(r+1). The bound at q=1/6 is 91/375.
        q = R(1, 6)
        deriv_tail = 12*q**2/(1-q)**3-12*q**2
        self.assertEqual(deriv_tail, R(91, 375))
        self.assertLess(deriv_tail, 6*R(4, 25))

        # The omitted terms beyond the 37x37 box have r>=19, hence
        # Q>=ceil(3*r^2/4). Use Q q^Q decreasing and r+1>=20.
        with mp.workdps(65):
            first_omitted = (3*19**2+3)//4
            bound = 6*19*first_omitted*mp.mpf(6)**(-first_omitted)/(1-mp.mpf(1)/2)
            self.assertLess(bound, mp.mpf("1e-200"))
            sixth = mp.mpf(1)/6
            signed_q = -mp.exp(-mp.pi/mp.sqrt(3))
            self.assertTrue(mp.mpf(4)/25 < -signed_q < sixth)
            r1 = (2*mp.pi**2/mp.beta(2*sixth, 2*sixth)**2
                  * abs(theta(signed_q, 0, 0, 1))/theta(signed_q, 2*sixth, 2*sixth))
            r2 = theta(signed_q, sixth, sixth)/theta(signed_q, 3*sixth, 3*sixth)
            # Numerical diagnostics, not proofs of these two equalities.
            self.assertLess(abs(r1-mp.mpf("0.5")), mp.mpf("1e-48"))
            self.assertLess(abs(r2-mp.power(2, -2*sixth*2)), mp.mpf("1e-48"))
            relative_residue = mp.sqrt(r1*r2/2)*mp.power(2, 8*sixth)
            self.assertLess(abs(relative_residue-1), mp.mpf("1e-48"))
