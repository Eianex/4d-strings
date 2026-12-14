"""Exact character and primitive shell enumeration for the E6-IV control."""

from collections import Counter
from itertools import product
from math import gcd, lcm
from unittest import TestCase

from test_mixed_six_peer_controls import E6, _apply, _dot, _mul, _unit

# Three times the dual Gram matrix, verified against the root Gram below.
DUAL3 = (
    (4, 3, 5, 6, 4, 2),
    (3, 6, 6, 9, 6, 3),
    (5, 6, 10, 12, 8, 4),
    (6, 9, 12, 18, 12, 6),
    (4, 6, 8, 12, 10, 5),
    (2, 3, 4, 6, 5, 4),
)


def _chars(q):
    out = set()
    for a in product(range(q), repeat=6):
        x = _apply(a, E6)
        norm = _dot(a, x)
        assert norm % 2 == 0
        if norm // 2 % q == 0:
            out.add(tuple(v % q for v in x))
    return out


def _mod_six(x):
    return tuple(a % 6 for a in x)


def _order(character):
    return lcm(*(6 // gcd(6, a) for a in character))


def _weyl_orbit(initial):
    """Weyl orbit in simple-root pairings, rather than root coefficients."""
    seen, pending = {initial}, [initial]
    while pending:
        x = pending.pop()
        for i, root in enumerate(E6):
            y = tuple(a - x[i] * b for a, b in zip(x, root, strict=True))
            if y not in seen:
                seen.add(y)
                pending.append(y)
    return seen


class E6OscillatorControl(TestCase):
    def test_complete_principal_shell_by_weyl_orbits_and_local_characters(self):
        self.assertEqual(_mul(E6, DUAL3), [tuple(3 * x for x in row) for row in _unit(6)])
        c2, c3 = _chars(2), _chars(3)
        self.assertEqual((len(c2), len(c3)), (28, 81))
        chars = {_mod_six(tuple(3 * a + 4 * b for a, b in zip(u, v, strict=True)))
                 for u in c2 for v in c3}
        self.assertEqual(Counter(map(_order, chars)), {1: 1, 2: 27, 3: 80, 6: 2160})
        # z_j=6(p,alpha_j), |z_j|<=4 by Cauchy. Work in a dominant Weyl
        # chamber and restore all allowed charges by their exact finite orbits.
        dominant = {z for z in product(range(5), repeat=6) if _dot(z, _apply(z, DUAL3)) == 36}
        self.assertEqual(dominant, {(3, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 3), (0, 0, 1, 0, 1, 0)})
        orbits = sorted(len(_weyl_orbit(z)) for z in dominant)
        self.assertEqual(orbits, [27, 27, 2160])
        shell = Counter(_mod_six(x) for z in dominant for x in _weyl_orbit(z))
        self.assertTrue(shell.keys() <= chars)
        self.assertEqual(
            Counter((_order(c), shell[c]) for c in chars),
            {(1, 0): 1, (2, 2): 27, (3, 0): 80, (6, 1): 2160},
        )
        self.assertIn((0,) * 6, chars)  # only this coset additionally contains p=0

    def test_order_six_shift_e6_neutral_triples_and_saturated_root_lifts(self):
        h = (0, 0, 1, 0, 1, 0)
        waves = []
        for k, lim in enumerate((4, 6, 8), 1):
            values = [tuple(x for x in range(-lim, lim + 1) if (x - k * a) % 6 == 0) for a in h]
            wave = {z: n for z in product(*values) if (n := _dot(z, _apply(z, DUAL3))) <= 36*k}
            waves.append(wave)
        self.assertEqual([Counter(w.values()) for w in waves], [{36: 1}, {72: 9}, {36: 2, 108: 10}])
        triples = [
            (a, b, c)
            for a in waves[0]
            for b in waves[1]
            if (c := tuple(-x - y for x, y in zip(a, b, strict=True))) in waves[2]
        ]
        self.assertEqual(Counter(waves[2][c] for a, b, c in triples), {36: 2, 108: 3})
        # At saturated budget all E6-only momenta must lift. For these
        # three triples they differ from k*h by E6 roots or their sums,
        # so they pair integrally with every full fixed sublattice.
        for trio in triples:
            if waves[2][trio[2]] != 108:
                continue
            for k, z in enumerate(trio, 1):
                delta = tuple((x - k * y) // 6 for x, y in zip(z, h, strict=True))
                self.assertTrue(all(x % 3 == 0 for x in _apply(delta, DUAL3)))

    def test_surviving_e6_roots_by_primitive_shift_order(self):
        roots = _weyl_orbit(E6[0])
        self.assertEqual(len(roots), 72)
        roots_in_coordinates = [tuple(a // 3 for a in _apply(r, DUAL3)) for r in roots]
        self.assertEqual({_apply(r, E6) for r in roots_in_coordinates}, roots)
        labels = {_mod_six(tuple(3*a + 4*b for a, b in zip(u, v, strict=True)))
                  for u in _chars(2) for v in _chars(3)}
        observed = {
            (_order(c), sum(_dot(c, r) % 6 == 0 for r in roots_in_coordinates)) for c in labels
        }
        self.assertEqual(observed, {(1, 72), (2, 40), (3, 18), (6, 10)})
