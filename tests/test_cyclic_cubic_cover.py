"""Exact checks for cyclic mixed-order coverings and vacuum energies."""
from fractions import Fraction
from math import gcd
from unittest import TestCase

from strings4d.cyclic_cubic_cover import (
    cubic_cover_genus,
    minimum_mixed_cover,
    power_vacuum_ratio,
)
from strings4d.divisor_profile import divisors


def orbit_lengths(length, step):
    remaining = set(range(length))
    sizes = []
    while remaining:
        start = i = remaining.pop()
        size = 1
        i = (i + step) % length
        while i != start:
            remaining.remove(i)
            size += 1
            i = (i + step) % length
        sizes.append(size)
    return sizes


def direct_vacuum(n, exponent):
    return sum(
        Fraction(-1, 24 * block)
        for original in divisors(n)
        for block in orbit_lengths(original, exponent)
    )


class TestCyclicCubicCover(TestCase):
    def test_comparison(self):
        self.assertEqual(minimum_mixed_cover(6), (1, (1, 2, 3)))
        self.assertEqual(minimum_mixed_cover(12), (3, (5, 3, 4)))
        self.assertIsNone(minimum_mixed_cover(11))
        self.assertIsNone(minimum_mixed_cover(8))
        self.assertEqual(cubic_cover_genus(6, (1, 1, 4)), 2)
        self.assertEqual(cubic_cover_genus(11, (1, 1, 9)), 5)

    def test_minimum_against_exhaustive_neutral_triples(self):
        for n in range(2, 361):
            with self.subTest(n=n):
                # Unit rescaling puts the primitive exponent at one.
                values = []
                for b in range(1, n):
                    c = (-1 - b) % n
                    if c and gcd(n, b) > 1 and gcd(n, c) > 1:
                        branch_cycles = sum(len(orbit_lengths(n, a)) for a in (1, b, c))
                        values.append((n + 2 - branch_cycles) // 2)
                found = minimum_mixed_cover(n)
                self.assertEqual(found[0] if found else None, min(values, default=None))
                if found:
                    genus, (a, b, c) = found
                    self.assertEqual((a + b + c) % n, 0)
                    self.assertEqual(gcd(n, a), 1)
                    self.assertTrue(all(1 < gcd(n, k) < n for k in (b, c)))
                    self.assertEqual(cubic_cover_genus(n, (a, b, c)), genus)

    def test_power_vacuum_against_cycle_enumeration(self):
        for n in range(1, 61):
            with self.subTest(n=n):
                squarefree = not any(n % (p*p) == 0 for p in range(2, n+1))
                primitive = direct_vacuum(n, 1)
                for a in range(n):
                    ratio = power_vacuum_ratio(n, a)
                    self.assertEqual(ratio, direct_vacuum(n, a) / primitive)
                    if squarefree:
                        self.assertEqual(ratio, gcd(n, a))
        self.assertNotEqual(power_vacuum_ratio(4, 2), 2)
