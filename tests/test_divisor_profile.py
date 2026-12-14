"""Deterministic regressions using integers and exact rational numbers."""
from fractions import Fraction
from math import gcd, lcm, prod
from unittest import TestCase

from strings4d.divisor_profile import (
    divisors,
    minimal_orbit_profile,
    sewing_det,
    sewing_gram_entry,
    sewing_kernel,
)


def det_by_elimination(matrix):
    rows = [row.copy() for row in matrix]
    out = Fraction(1)
    for i, row in enumerate(rows):
        pivot = row[i]
        if not pivot:
            raise AssertionError("a leading pivot of the Gram matrix vanished")
        out *= pivot
        for following in rows[i + 1:]:
            scale = following[i] / pivot
            for j in range(i, len(rows)):
                following[j] -= scale * row[j]
    return out


class TestDivisorProfile(TestCase):
    def test_orders_six_and_eleven(self):
        self.assertEqual(minimal_orbit_profile(6), (36, {1: 2, 2: 4, 3: 3, 6: 6}))
        self.assertEqual(minimal_orbit_profile(11), (121, {1: 10, 11: 11}))
        self.assertEqual(sewing_det(6), Fraction(1, 324))
        self.assertEqual(sewing_det(11), Fraction(10, 121))

    def test_kernel_and_determinant_exact(self):
        for n in range(1, 361):
            with self.subTest(n=n):
                ds = divisors(n)
                k = sewing_kernel(n)
                self.assertEqual(k, [[sewing_gram_entry(d, e) for e in ds] for d in ds])
                self.assertEqual(det_by_elimination(k), sewing_det(n))
                self.assertGreater(sewing_det(n), 0)

    def test_constructed_actions_and_independent_minimum(self):
        for n in range(1, 361):
            with self.subTest(n=n):
                size, orbits = minimal_orbit_profile(n)
                blocks = {d: count * (n // d) for d, count in orbits.items()}
                self.assertEqual(sum(blocks.values()), size)
                for d in divisors(n):
                    self.assertEqual(sum(b for s, b in blocks.items() if s % d == 0) * d, size)
                # Independent denominators: count reduced residues directly instead of factoring.
                indices = divisors(n)
                den = [Fraction(sum(gcd(j, t) == 1 for j in range(1, t + 1)), n * t)
                       .denominator for t in indices]
                self.assertEqual(lcm(*den), size)
                primes = [p for p in divisors(size // n) if len(divisors(p)) == 2]
                expected_orbits = []
                for p in primes:
                    a, power = 0, p
                    while n % power == 0:
                        a, power = a + 1, power * p
                    expected_orbits.append(p + a * (p - 1))
                self.assertEqual(sum(orbits.values()), prod(expected_orbits))

    def test_prime_power_12_uses_fewer_labels_than_full_shear(self):
        size, orbits = minimal_orbit_profile(12)
        self.assertEqual(size, 72)
        self.assertEqual(sum(orbits.values()), 20)
        permutation = []
        for stabilizer_order, count in orbits.items():
            step_count = 12 // stabilizer_order
            for _ in range(count):
                first = len(permutation)
                permutation.extend(range(first + 1, first + step_count))
                permutation.append(first)
        self.assertEqual(len(permutation), size)
        power = list(range(size))
        for exponent in range(1, 13):
            power = [permutation[i] for i in power]
            self.assertEqual(sum(i == j for i, j in enumerate(power)), 6 * gcd(exponent, 12))
