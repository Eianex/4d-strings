"""Exact controls for the right-moving bulk hypermultiplet Ward identity."""
import unittest
from fractions import Fraction as F
from itertools import combinations_with_replacement, product

from test_mixed_six_a24_one_cycle_yukawa import RIGHT, SHIFT, A, P, Q
from test_mixed_six_a24_spectator_shift import projected


def minimum_candidates(a, ramond):
    """Enumerate all active pairs below the mass bound and their spectator weights."""
    delta = F(1, 2) if ramond else F(0)
    # Any active charge of magnitude > 1 already costs more than h=1/2.
    allowed = range(-2, 3)
    result = set()
    for m, n in product(allowed, repeat=2):
        x, y = m + delta + a, n + delta - a
        base = a * (1 - a) + (x*x + y*y) / 2
        if base > F(1, 2):
            continue
        for s, t in product(allowed, repeat=2):
            u, v = s + delta, t + delta
            if (m + n + s + t) % 2 != (0 if ramond else 1):
                continue
            if base + (u*u + v*v) / 2 <= F(1, 2):
                result.add((x, y))
    return result


class TestBulkHyperWard(unittest.TestCase):
    def test_exact_shells_including_the_untwisted_boundary(self):
        for d in range(2, 25):
            for k in range(1, d):
                a = F(k, d)
                self.assertEqual(minimum_candidates(a, False), {(a, 1-a), (a-1, -a)})
                self.assertEqual(minimum_candidates(a, True), {(a-F(1, 2), F(1, 2)-a)})
        self.assertEqual(minimum_candidates(F(0), False), {(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)})  # noqa: E501
        self.assertEqual(minimum_candidates(F(0), True), set(product((F(-1, 2), F(1, 2)), repeat=2)))  # noqa: E501

    def test_three_hypers_fail_even_when_a_right_rotation_is_trivial(self):
        # The six cyclic order-divisor triples are only a subset of the proof.
        for ks in product(range(6), (0, 2, 4), (0, 3)):
            if sum(ks) % 6:
                continue
            ar, br, cn = (minimum_candidates(F(k, 6), r) for k, r in zip(ks, (True, True, False), strict=False))  # noqa: E501
            ar, br = ({sum(p) for p in allowed if sum(p) == 0} for allowed in (ar, br))
            cn = {sum(p) for p in cn if sum(p)}
            self.assertEqual((ar, br, cn), ({0}, {0}, {-1, 1}))
            self.assertNotIn(0, {a + b + c for a, b, c in product(ar, br, cn)})
        # Issue #166: replacing the scalar by a vector NS spectator allows neutrality.
        self.assertIn((0, 0), minimum_candidates(F(0), False))

    def test_two_prime_subgroups_have_different_fixed_planes(self):
        candidates = set()
        for vals in combinations_with_replacement(range(1, 6), 3):
            fixed2 = {j for j, v in enumerate(vals) if 2*v % 6 == 0}
            fixed3 = {j for j, v in enumerate(vals) if 3*v % 6 == 0}
            if sum(vals) % 6 == 0 and fixed2 and fixed3:
                self.assertEqual((len(fixed2), len(fixed3)), (1, 1))
                self.assertTrue(fixed2.isdisjoint(fixed3))
                candidates.add(vals)
        self.assertEqual(candidates, {(1, 2, 3), (3, 4, 5)})

    def test_projected_a24_rrns_witness_uses_all_three_planes(self):
        rows = []
        for k, (p, target) in enumerate(zip((P, Q, A), RIGHT, strict=False), 1):
            (r,) = (r for a, r in projected(SHIFT, -k)[p] if tuple(6*x for x in a) == target and r[0] < 0)  # noqa: E501
            rows.append(tuple(6*x - (3 if k == 3 else 0) for x in r[1:]))
        self.assertEqual(rows, [(2, 1, 0), (1, -1, 3), (-3, 0, -3)])
        self.assertEqual(list(map(sum, zip(*rows, strict=False))), [0, 0, 0])
        for k in (1, 2, 3):
            angles = tuple(F(-k*v, 6) % 1 for v in (1, 2, -3))
            self.assertGreater(sum(a*(1-a)/2 for a in angles), 0)
        self.assertTrue(all(v % 6 for v in (1, 2, -3)))


if __name__ == "__main__":
    unittest.main()
