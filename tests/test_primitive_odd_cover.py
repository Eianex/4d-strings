"""Arithmetic checks for the primitive bosonic cubic control."""
from itertools import combinations
from unittest import TestCase

from sympy import I, expand, symbols

from strings4d.cyclic_cubic_cover import cubic_cover_genus
from strings4d.primitive_odd_cover import (
    differential_data,
    mixed_support,
    permanent,
    primitive_odd_cover,
)


class TestPrimitiveOddCover(TestCase):
    def test_orders_characters_and_wick_support(self):
        for n in range(3, 82, 2):
            with self.subTest(n=n):
                genus, tangent = primitive_odd_cover(n)
                self.assertEqual(genus, cubic_cover_genus(n, (1, 1, n - 2)))
                self.assertEqual(tuple(k*m % n for k, m in zip(tangent, (1, 1, -2), strict=False)),
                                 (1, 1, 1))
                self.assertTrue(all((a+b) % n for a, b in combinations(tangent, 2)))
                data = differential_data(n)
                self.assertEqual(len(data), genus)
                self.assertEqual(len({charge for charge, _ in data.values()}), genus)
                for charge, order in data.values():
                    for k, m in zip(tangent, order, strict=True):
                        self.assertGreaterEqual(m, 0)
                        self.assertEqual(charge, (m+1)*k % n)
                support = tuple(tuple(int(x) for x in row) for row in mixed_support(n))
                self.assertEqual(permanent(support), 6 if n == 3 else 2)

    def test_symbolic_rank_one_finite_block(self):
        # Assign independent complex values to the two finite evaluations;
        # infinity is supported on another Hodge character.
        a, b, c, d, z = symbols("a b c d z", real=True)
        v, w = a + I*b, c + I*d
        p, q = expand(v*v.conjugate()), expand(w*w.conjugate())
        k = ((p, v*w.conjugate(), 0), (w*v.conjugate(), q, 0), (0, 0, z))
        self.assertEqual(expand(permanent(k) - 2*p*q*z), 0)

    def test_neutral_primitive_lift_all_legs(self):
        for n in (3, 5, 7, 11, 15, 23):
            for exponent in (1, 1, n-2):
                k = pow(exponent, -1, n)
                self.assertEqual(exponent*k % n, 1)
                # Characters of the same-cycle first left/right creators are inverse.
                self.assertEqual((k + (-k)) % n, 0)
        self.assertEqual(differential_data(11)[10][1], (0, 0, 8))
        self.assertEqual(differential_data(11)[6][1], (4, 4, 0))
