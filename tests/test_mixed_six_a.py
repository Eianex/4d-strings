"""Independent contraction check, deck arithmetic, and precision control."""
from fractions import Fraction as Q
from itertools import product
from unittest import TestCase

from mpmath import mp
from sympy import I, expand

from strings4d.mixed_six_a import (
    deck_rotate,
    diagonal_projection,
    equianharmonic_torus_wick,
    three_bilinears,
)


def wick_pairings(labels):
    if not labels:
        yield ()
        return
    for i, endpoint in enumerate(labels[1:], 1):
        for rest in wick_pairings(labels[1:i] + labels[i+1:]):
            yield ((labels[0], endpoint),) + rest


class TestMixedSixA(TestCase):
    def test_exact_deck_stabilizers_and_projection(self):
        points = list(product([Q(i, 6) for i in range(6)], repeat=2))
        by_order = {}
        for point in points:
            other = deck_rotate(point)
            orbit = [point]
            while other != point:
                orbit.append(other)
                other = deck_rotate(other)
            by_order.setdefault(6 // len(orbit), set()).add(point)
        self.assertEqual(by_order[6], {(Q(0), Q(0))})
        self.assertEqual(by_order[3], {(Q(1, 3), Q(1, 3)), (Q(2, 3), Q(2, 3))})
        self.assertEqual(by_order[2], {(Q(1, 2), 0), (0, Q(1, 2)), (Q(1, 2), Q(1, 2))})
        for step in (1, 2, 3):
            cycles = diagonal_projection(step)
            self.assertEqual(len(cycles), step)
            self.assertTrue(all(len(cycle) == 6 // step for cycle in cycles))
            sets = {frozenset(cycle) for cycle in cycles}
            first = sets.copy().pop()
            translated = [frozenset((i + r) % 6 for i in first) for r in range(6)]
            self.assertEqual(set(translated), sets)

    def test_exact_wick_count_with_complex_pair_data(self):
        pairs = {(0, 1): 2 + 3*I, (0, 2): -4 + 0*I, (1, 2): 5 - 2*I}
        left = tuple(pairs.values())
        mixed = -2

        def covariance(a, b):
            (side_a, i), (side_b, j) = a, b
            if side_a != side_b:
                return mixed
            value = pairs[tuple(sorted((i, j)))]
            return value if side_a == "L" else value.conjugate()

        values = []
        for pattern in wick_pairings(tuple(product(("L", "R"), range(3)))):
            contribution = 1
            for a, b in pattern:
                contribution *= covariance(a, b)
            values.append(contribution)
        self.assertEqual(len(values), 15)
        exact_sum = expand(sum(values))
        self.assertEqual(exact_sum, three_bilinears(mixed, left))
        real, imag = exact_sum.as_real_imag()
        self.assertLess(real, 0)
        self.assertEqual(imag, 0)

    def test_equianharmonic_torus_precision_and_symmetry(self):
        low, high = mp.clone(), mp.clone()
        low.dps, high.dps = 60, 85
        first = equianharmonic_torus_wick(low)
        second = equianharmonic_torus_wick(high)
        tol = high.mpf("1e-50")
        self.assertEqual(len(second), 6)
        for a, b in zip(first, second, strict=True):
            self.assertLess(abs(a - b), tol)
            self.assertLess(abs(b - second[0]), tol)
            self.assertLess(b, -6 * (high.pi / (high.sqrt(3) / 2))**3 + tol)
