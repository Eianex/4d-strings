"""Exact right-plane controls for the order-2/order-3 gluing criterion."""

from fractions import Fraction
from itertools import combinations_with_replacement, product
from math import gcd, lcm
from unittest import TestCase

# A monomial matrix is encoded by its output row and phase in sixths for
# each input column. No floating-point roots of unity are needed.
IDENTITY = ((0, 1, 2), (0, 0, 0))
B = ((0, 1, 2), (0, 2, 4))
A_DISTINCT = ((0, 1, 2), (3, 0, 3))
A_COMMON = ((0, 1, 2), (0, 3, 3))
A_SWAP = ((1, 0, 2), (0, 0, 3))


def _product(a, b):
    p, e = a
    q, d = b
    return tuple(p[j] for j in q), tuple((e[j] + d[i]) % 6 for i, j in enumerate(q))


def _power(a, n):
    result = IDENTITY
    for _ in range(n):
        result = _product(result, a)
    return result


def _generated(a, b):
    group = {IDENTITY}
    frontier = [IDENTITY]
    while frontier:
        x = frontier.pop()
        for g in (a, b):
            y = _product(g, x)
            if y not in group:
                group.add(y)
                frontier.append(y)
    return group


def _spectrum(a):
    p, e = a
    remaining = set(range(3))
    exponents = []
    while remaining:
        i = min(remaining)
        j = i
        n = s = 0
        while j in remaining:
            remaining.remove(j)
            s += e[j]
            n += 1
            j = p[j]
        assert j == i
        exponents.extend(Fraction(s + 6 * k, n) % 6 for k in range(n))
    return tuple(sorted(exponents))


def _vacuum(spectrum):
    twists = [a / 6 for a in spectrum]
    return sum(x * (1 - x) for x in twists) / 2


class PrimePlaneTest(TestCase):
    def test_all_order_six_su3_spectra(self):
        spectra = {
            r for r in combinations_with_replacement(range(6), 3)
            if sum(r) % 6 == 0 and lcm(*(6 // gcd(a, 6) for a in r)) == 6
        }
        self.assertEqual(spectra, {(0, 1, 5), (1, 1, 4), (2, 5, 5), (1, 2, 3), (3, 4, 5)})
        self.assertEqual(
            {r for r in spectra if r.count(1) + r.count(5) == 1 and 0 not in r},
            {(1, 2, 3), (3, 4, 5)},
        )

    def test_half_traces_recover_the_fixed_line_projections(self):
        # Coordinates in the rational basis (1, omega).
        phases = ((1, 0), (1, 1), (0, 1), (-1, 0), (-1, -1), (0, -1))
        for spectrum, expected in {
            (0, 1, 5): (1, 0, 0),
            (1, 2, 3): (0, 1, 0),
            (3, 4, 5): (0, 0, 1),
            (1, 1, 4): (Fraction(1, 2), Fraction(1, 2), 0),
            (2, 5, 5): (Fraction(1, 2), 0, Fraction(1, 2)),
        }.items():
            alpha, beta = (Fraction(sum(phases[i][k] for i in spectrum), 2) for k in range(2))
            t = (1 - alpha - beta) / 3
            self.assertEqual((alpha + t, beta + t, t), expected)

    def test_commuting_and_noncommuting_pair_certificates(self):
        self.assertEqual(_spectrum(B), (0, 2, 4))
        for a, expected, vacuum, size in (
            (A_COMMON, (0, 1, 5), Fraction(5, 36), 6),
            (A_DISTINCT, (1, 2, 3), Fraction(11, 36), 6),
            (A_SWAP, (1, 1, 4), Fraction(1, 4), 18),
        ):
            r = _product(a, B)
            self.assertEqual(_spectrum(a), (0, 3, 3))
            self.assertEqual(_spectrum(r), expected)
            self.assertEqual(_vacuum(_spectrum(r)), vacuum)
            group = _generated(a, B)
            self.assertEqual(len(group), size)
            self.assertTrue(all(_power(g, 6) == IDENTITY for g in group))
        self.assertEqual(_product(A_DISTINCT, B), _product(B, A_DISTINCT))
        self.assertNotEqual(_product(A_SWAP, B), _product(B, A_SWAP))

    def test_fixed_plane_is_detectable_in_minimal_ramond_chiralities(self):
        for nums, want in (((3, 0, -3), 2), ((0, 2, -2), 2), ((2, 2, -4), 1),
                           ((1, 2, -3), 1), ((1, 1, -2), 1)):
            v = tuple(Fraction(x, 6) for x in nums)
            eta = tuple(x % 1 for x in v)
            possible = [
                (x - Fraction(1, 2),) if x else (Fraction(-1, 2), Fraction(1, 2))
                for x in eta
            ]
            vacuum = sum(x * (1 - x) for x in eta) / 2
            parities = set()
            for h in product(*possible):
                self.assertEqual(vacuum + sum(x * x for x in h) / 2, Fraction(3, 8))
                q = tuple(a - b for a, b in zip(h, v, strict=True))
                self.assertTrue(all(x % 1 == Fraction(1, 2) for x in q))
                parities.add((sum(q) - Fraction(1, 2)) % 2)
            self.assertEqual(len(parities), want)

    def test_noncommuting_group_is_symmetric_three_times_scalar_three(self):
        bprime = _product(_product(A_SWAP, B), A_SWAP)
        central = _product(B, bprime)
        contrast = _product(B, _power(bprime, 2))
        self.assertEqual(central, ((0, 1, 2), (2, 2, 2)))
        self.assertEqual(_product(_product(A_SWAP, contrast), A_SWAP), _power(contrast, 2))
        s3 = _generated(A_SWAP, contrast)
        self.assertEqual(len(s3), 6)
        self.assertEqual(s3 & {IDENTITY, central, _power(central, 2)}, {IDENTITY})
        self.assertEqual(
            {_product(_power(central, n), g) for n in range(3) for g in s3},
            _generated(A_SWAP, B),
        )
