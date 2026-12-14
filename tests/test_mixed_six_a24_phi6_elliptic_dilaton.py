"""Algebraic checks of the finite-radius dilaton and meson F equations."""

import unittest

from sympy import Rational, expand, simplify, symbols


class TestA24EllipticDilaton(unittest.TestCase):
    def test_degree_defect_and_opposite_signs(self):
        d, c, kappa, a, g = symbols("d c kappa alpha g", positive=True)
        ratio_s = -1 - a / kappa
        ratio_m = (g - c) / (d + c)
        self.assertEqual(simplify(ratio_m + 1), (d + g) / (d + c))
        self.assertTrue(simplify(ratio_m + 1).is_positive)
        self.assertTrue((ratio_s + 1).is_negative)
        defect = d + g + (d + c) * a / kappa
        self.assertEqual(expand((d + c) * ratio_s + defect - g + c), 0)

    def test_mass_deformation_exponent_for_every_heavy_rank(self):
        lam, d = symbols("lambda d", positive=True)
        for r in range(6):
            f, p = 10 - r, 1 + r
            slope = lam * d / (p * d + f)
            meson_weight = f * slope / (p * d)
            self.assertEqual(simplify(lam / p - meson_weight - slope), 0)
            self.assertEqual(slope.subs(d, 1), lam / (p + f))
            self.assertEqual(slope.subs(d, 2), 2 * lam / (12 + r))
            self.assertGreater(Rational(f, p), 0)
