"""Conservation of the toralized left charges in the IV shift candidate."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from unittest import TestCase

from test_mixed_six_e6_color_block import shell
from test_mixed_six_e6_oscillator import DUAL3
from test_mixed_six_peer_controls import E6, _apply, _dot, _rank, _unit

# Parent simple-root bases, except the D4 on nodes (3,4,5,2) of copy 0.
D4G = tuple(tuple(E6[i][j] for j in (2, 3, 4, 1)) for i in (2, 3, 4, 1))
D4DUAL = ((1, 1, Q(1, 2), Q(1, 2)), (1, 2, 1, 1),
          (Q(1, 2), 1, 1, Q(1, 2)), (Q(1, 2), 1, Q(1, 2), 1))
E6DUAL = tuple(tuple(Q(x, 3) for x in row) for row in DUAL3)
SHIFTS = ((1, 1, 1, 1), (1, -3, 1, 1, 1, 1), (2, 2, 2, -6, 2, 2))
DUALS = (D4DUAL, E6DUAL, E6DUAL)
# Rotational ground energies times 72; denominators follow from the
# one-real-boson contribution t(1-t)/4.
LIMITS = ((14, 8, 18), (22, 16, 18), (24, 24, 0))


def energy72(z, dual):
    return _dot(z, _apply(z, dual))


def low_shell(t, dual, k, bound):
    # z_i = 6(p, alpha_i), so by Cauchy z_i^2 <= 2*energy72.
    lim = isqrt(2*bound)
    coordinates = [
        [x for x in range(-lim, lim + 1) if (x - k*a) % 6 == 0] for a in t
    ]
    return [z for z in product(*coordinates) if energy72(z, dual) <= bound]


def minus_sum(a, b):
    return tuple(-x-y for x, y in zip(a, b, strict=True))



class E6HiddenCartan(TestCase):
    def test_subsystem_embeddings_and_shifts(self):
        for gram, dual in ((D4G, D4DUAL), (E6, E6DUAL)):
            self.assertEqual([_apply(r, dual) for r in gram], _unit(len(gram)))
        u = _unit(6)
        hi = (1, 2, 2, 3, 2, 1)
        systems = (
            (u[0], u[2], u[3], u[4], u[5], hi),
            (u[0], u[2], u[4], u[5], u[1], tuple(-x for x in hi)),
        )
        for (roots, t, edges, charges) in zip(
            systems, SHIFTS[1:], ({(0, 1), (1, 2), (2, 3), (3, 4)},
                                  {(0, 1), (2, 3), (4, 5)}),
            ((1,)*5 + (3,), (2,)*6), strict=True,
        ):
            self.assertEqual(_rank(roots), 6)
            self.assertEqual(tuple(_dot(r, t) for r in roots), charges)
            for i, a in enumerate(roots):
                for j, b in enumerate(roots):
                    self.assertEqual(_dot(_apply(a, E6), b),
                                     2 if i == j else -int(tuple(sorted((i, j))) in edges))

    def test_minima_match_the_rotational_vacuum_energies(self):
        for i, (t, dual, limits, exponents, sizes) in enumerate(zip(
            SHIFTS, DUALS, LIMITS, ((1, 3, 3, 5), (1, 2, 3, 3, 4, 5), (2, 4)*3),
            ((4, 1, 8), (6, 3, 2), (9, 9, 1)), strict=True,
        )):
            for k, (limit, size) in enumerate(zip(limits, sizes, strict=True), 1):
                twists = [k*m % 6 for m in exponents]
                self.assertEqual(sum(m*(6-m) for m in twists), 2*limit)
                pts = low_shell(t, dual, k, limit)
                self.assertEqual(Counter(energy72(z, dual) for z in pts), {limit: size},
                                 (i, k))

    def test_the_hidden_A5_plus_A1_cartan_forbids_the_saturated_color_pairing(self):
        t, d, limits = SHIFTS[1], DUALS[1], LIMITS[1]
        a, b = [low_shell(t, d, k, limits[k-1]) for k in (1, 2)]
        sums = Counter(energy72(minus_sum(x, y), d) for x, y in product(a, b))
        self.assertEqual(sums, {30: 12, 54: 6})
        self.assertGreater(min(sums), limits[2])

    def test_no_neutral_third_momentum_has_the_massless_weight(self):
        pair_energies = []
        for t, d, limits in zip(SHIFTS, DUALS, LIMITS, strict=True):
            a, b = [low_shell(t, d, k, limits[k-1]) for k in (1, 2)]
            pair_energies.append(Counter(energy72(minus_sum(u, v), d)
                                         for u, v in product(a, b)))
        self.assertEqual(pair_energies, [{18: 4}, {30: 12, 54: 6}, {0: 9, 48: 54, 72: 18}])
        hidden = {sum(p) for p in product(*pair_energies)}
        self.assertEqual(hidden, {48, 72, 96, 120, 144})

        # A massless third state could only have an E6 charge in its low
        # shell; we do not need to impose the glue constraints for a no-go.
        a, = shell(1)
        visible = Counter(energy72(c, E6DUAL) for b in shell(2)
                          if (c := minus_sum(a, b)) in shell(3))
        self.assertEqual(visible, {12: 2, 36: 3})
        self.assertEqual({e + v for e, v in product(hidden, visible)},
                         {60, 84, 108, 132, 156, 180})
        self.assertFalse(any((e+v) % 72 == 0 for e, v in product(hidden, visible)))
