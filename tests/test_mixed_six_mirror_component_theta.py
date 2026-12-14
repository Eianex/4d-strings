"""Exact finite checks for the component-resolved 6–3–2 theta tensor."""

import unittest
from itertools import product
from math import comb, isqrt

from test_mixed_six_mirror_origin_theta import er

PI = (1, -1)
U_B = (2, 2)  # coordinates in sixths
U_A = (1, 2)  # 1/pi + 1/2 in sixths


def norm(pair):
    a, b = pair
    return a*a-a*b+b*b


def labels(mu):
    a, b = mu
    return (any(c % 2 for c in mu), (a+b) % 3)


class TestMirrorComponentTheta(unittest.TestCase):
    def test_labels_against_actual_evaluations(self):
        for mu in product(range(6), repeat=2):
            lam = er(PI, mu)
            a, b = labels(mu)
            self.assertEqual(er(lam, U_A) != (0, 0), a)
            self.assertEqual(er(lam, U_B), er((4, 2), (b, 0)))
            self.assertEqual(er(lam, (4, 2)), (0, 0))

    def test_crt_and_projected_columns(self):
        # The 12 classes preserving both labels before the A projection
        # are the product of E[2] and E[pi], not a diagonal condition.
        residues = set()
        for mu in product(range(6), repeat=2):
            lam = er(PI, mu)
            residues.add((er(lam, U_A), er(lam, U_B)))
        self.assertEqual(len(residues), 12)
        self.assertEqual(len({a for a, _ in residues}), 4)
        self.assertEqual(len({b for _, b in residues}), 3)

    def test_series_coefficients_and_index_factors(self):
        cutoff = 240
        box = isqrt(4*cutoff//3)
        terms = {label: [0]*(cutoff+1)
                 for label in product((False, True), range(3))}
        all_terms = [0]*(cutoff+1)
        for mu in product(range(-box, box+1), repeat=2):
            n = norm(mu)
            if n <= cutoff:
                terms[labels(mu)][n] += 1
                all_terms[n] += 1
        self.assertEqual(all_terms[1], 6)
        for n in range(1, cutoff+1):
            self.assertLessEqual(all_terms[n], 6*n)
        expected_leading = {(False, 0): (0, 1), (False, 1): (4, 3),
                            (False, 2): (4, 3), (True, 0): (3, 6),
                            (True, 1): (1, 3), (True, 2): (1, 3)}
        for label, sequence in terms.items():
            n = next(i for i, count in enumerate(sequence) if count)
            self.assertEqual((n, sequence[n]), expected_leading[label])
        self.assertEqual(terms[False, 0][12], 6)

        def theta(scale, n):
            return all_terms[n//scale] if n % scale == 0 else 0

        for n in range(cutoff+1):
            t1, t3, t4, t12 = (theta(k, n) for k in (1, 3, 4, 12))
            self.assertEqual(terms[False, 0][n], t12)
            self.assertEqual(terms[True, 0][n], t3-t12)
            self.assertEqual(terms[False, 1][n], terms[False, 2][n])
            self.assertEqual(terms[True, 1][n], terms[True, 2][n])
            self.assertEqual(2*terms[False, 1][n], t4-t12)
            self.assertEqual(2*terms[True, 1][n], t1-t3-t4+t12)

    def test_exact_eta_product_for_minor(self):
        cutoff = 240
        box = isqrt(4*cutoff//3)
        counts = [0]*(cutoff+1)
        for mu in product(range(-box, box+1), repeat=2):
            n = norm(mu)
            if n <= cutoff:
                counts[n] += 1

        def theta(scale, n):
            return counts[n//scale] if n % scale == 0 else 0

        minor = [sum(theta(12, j)*theta(1, n-j)
                     - theta(4, j)*theta(3, n-j)
                     for j in range(n+1)) for n in range(cutoff+1)]
        eta = [0]*(cutoff+1)
        eta[1] = 6
        for k in range(6, cutoff+1, 6):
            eta = [sum((-1)**j*comb(4, j)*eta[n-k*j]
                       for j in range(5) if n >= k*j)
                   for n in range(cutoff+1)]
        self.assertEqual(minor, eta)
        self.assertEqual([(i, c) for i, c in enumerate(minor[:13]) if c],
                         [(1, 6), (7, -24)])
