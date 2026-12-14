"""Visible current-algebra block of the momentum cubic, before projection."""

from collections import Counter
from itertools import product
from unittest import TestCase

from test_mixed_six_e6_oscillator import DUAL3, _weyl_orbit
from test_mixed_six_peer_controls import E6, _apply, _dot

H = (0, 0, 1, 0, 1, 0)
SIMPLE = (0, 1, 3, 5)  # Outer A1, two adjacent A2 nodes, outer A1.


def norm108(left, right):
    """108 times the inner product in coordinates 6(p, alpha_i)."""
    return _dot(left, _apply(right, DUAL3))


def shell(k):
    lim = (4, 6, 8)[k - 1]
    coordinates = [
        [x for x in range(-lim, lim + 1) if (x - k * w) % 6 == 0]
        for w in H
    ]
    return {z for z in product(*coordinates) if norm108(z, z) <= 36*k}


def visible_orbit(z):
    seen = {z}
    queue = [z]
    for x in queue:
        for i in SIMPLE:
            y = tuple(a - x[i]*b for a, b in zip(x, E6[i], strict=True))
            if y not in seen:
                seen.add(y)
                queue.append(y)
    return seen


def visible_components(points):
    remaining = set(points)
    result = Counter()
    while remaining:
        orbit = visible_orbit(min(remaining))
        assert orbit <= remaining
        remaining -= orbit
        highest, = (z for z in orbit if all(z[i] >= 0 for i in SIMPLE))
        row = (tuple(highest[i] // 6 for i in SIMPLE), len(orbit),
               norm108(highest, highest), norm108(H, highest))
        result[row] += 1
    # The second central charge distinguishes rows counted twice here.
    return result


class E6ColorBlock(TestCase):
    def test_exact_unbroken_root_system(self):
        roots = _weyl_orbit(E6[0])
        survivors = {r for r in roots if norm108(H, r) % 18 == 0}
        positive = {E6[i] for i in SIMPLE}
        positive.add(tuple(a + b for a, b in zip(E6[1], E6[3], strict=True)))
        self.assertEqual(survivors, positive | {tuple(-x for x in z) for z in positive})
        self.assertTrue(all(norm108(H, r) == 0 for r in survivors))

    def test_visible_multiplet_labels(self):
        self.assertEqual(visible_components(shell(1)), {((0, 0, 0, 0), 1, 36, 36): 1})
        self.assertEqual(visible_components(shell(2)), {
            ((1, 0, 0, 0), 2, 72, 18): 1, ((0, 0, 0, 1), 2, 72, 18): 1,
            ((0, 0, 1, 0), 3, 72, 0): 1, ((0, 0, 0, 0), 1, 72, -36): 2,
        })
        self.assertEqual(visible_components(shell(3)), {
            ((1, 0, 0, 1), 4, 108, 0): 1, ((0, 1, 0, 0), 3, 108, -36): 1,
            ((0, 0, 1, 0), 3, 108, 36): 1, ((0, 0, 0, 0), 1, 36, 0): 2,
        })

    def test_saturated_neutral_triples_are_one_color_pairing(self):
        pair = {b: tuple(-a - x for a, x in zip(H, b, strict=True))
                for b in shell(2)}
        triplet = visible_orbit((0, 0, -4, 6, -4, 0))
        partner = visible_orbit((0, 6, -3, 0, -3, 0))
        saturated = {b: c for b, c in pair.items() if c in shell(3)
                     and norm108(c, c) == 108}
        self.assertEqual(set(saturated), triplet)
        self.assertEqual(set(saturated.values()), partner)
        self.assertEqual(len(saturated), 3)
        for b, c in saturated.items():
            self.assertEqual((norm108(H, b), norm108(H, c), norm108(b, c)), (0, -36, -72))
            self.assertEqual(tuple(norm108(H, x) for x in (H, b, c)), (36, 0, -36))
