# ruff: noqa: E501, E741, B007, B905
"""Remaining IV shift characters: conserved left charges at weight one."""

from collections import Counter
from itertools import combinations, product
from math import gcd
from unittest import TestCase

from test_mixed_six_e6_hidden_cartan import (
    DUALS,
    E6DUAL,
    LIMITS,
    SHIFTS,
    energy72,
    low_shell,
    minus_sum,
)
from test_mixed_six_e6_oscillator import _chars, _mod_six, _order, _weyl_orbit
from test_mixed_six_peer_controls import E6, _apply, _difference, _dot, _mul, _rank, _unit, _weyl

ZERO = (0,)*6
HALF = (3, 0, 0, 0, 0, 0)


def glue_residue(z, t, k):
    """Three times pairing of p-kt with omega_1, modulo three."""
    value = _dot([x-k*y for x, y in zip(z, t, strict=True)], E6DUAL[0])/2
    assert value.denominator == 1
    return int(value) % 3


def right_two_glue(z):
    # Projections of the lifts of (3,0) and (0,3) plane pairings.
    t = SHIFTS[0]
    corrected = tuple((x-2*y)//6 for x, y in zip(z, t, strict=True))
    return all(_dot(corrected, w) % 2 == 0
               for w in ((5, 6, 4, 3), (4, 6, 5, 3)))


def hidden_profiles(shift, require_pure_left_glue, right_glue=False):
    counts = Counter()
    for a, b in product(low_shell(shift, E6DUAL, 1, 12),
                        low_shell(shift, E6DUAL, 2, 24)):
        visible = (a, b, minus_sum(a, b))
        ev = tuple(energy72(z, E6DUAL) for z in visible)
        limits = (12-ev[0], 24-ev[1])
        block_pairs = []
        for i, (t, dual, base) in enumerate(zip(SHIFTS, DUALS, LIMITS, strict=True)):
            first = low_shell(t, dual, 1, int(base[0]+limits[0]))
            second = low_shell(t, dual, 2, int(base[1]+limits[1]))
            pats = Counter()
            for u, v in product(first, second):
                triple = (u, v, minus_sum(u, v))
                e = tuple(energy72(w, dual) for w in triple)
                if right_glue and i == 0 and not right_two_glue(v):
                    continue
                if e[2] + ev[2] > 72:
                    continue
                g = tuple(glue_residue(w, t, k) for k, w in enumerate(triple, 1)) if i else (0,)*3
                pats[e, g] += 1
            block_pairs.append(pats)
        vg = tuple(glue_residue(w, shift, k) for k, w in enumerate(visible, 1))
        for (e0, _), (e2, g2), (e3, g3) in product(*block_pairs):
            if tuple(sum(v) for v in zip(ev, e0, e2, e3, strict=True)) != (72,)*3:
                continue
            if require_pure_left_glue and any((x+y+2*z) % 3 for x, y, z in zip(vg, g2, g3, strict=True)):
                continue
            if right_glue and (g2[2]+g3[2]) % 3:
                continue
            counts[e0, e2, e3] += (
                block_pairs[0][e0, (0,)*3] * block_pairs[1][e2, g2] * block_pairs[2][e3, g3]
            )
    return counts


class E6IVShiftCensus(TestCase):
    def test_all_order_two_characters_are_one_weyl_orbit(self):
        chars = {_mod_six(tuple(3*a + 4*b for a, b in zip(u, v, strict=True)))
                 for u in _chars(2) for v in _chars(3)}
        order_two = {c for c in chars if _order(c) == 2}
        self.assertEqual(len(order_two), 27)
        self.assertEqual(order_two, {_mod_six(z) for z in _weyl_orbit(HALF)})

    def test_order_two_shift_has_no_conserved_massless_left_triple_even_before_glue(self):
        self.assertEqual(hidden_profiles(HALF, False), {})

    def test_trivial_shift_leaves_four_energy_profiles(self):
        glued = {
            ((14, 32, 54), (34, 16, 18), (24, 24, 0)): 72,
            ((14, 8, 18), (34, 40, 54), (24, 24, 0)): 144,
            ((26, 32, 18), (22, 16, 54), (24, 24, 0)): 72,
            ((26, 8, 54), (22, 40, 18), (24, 24, 0)): 144,
        }
        self.assertEqual(hidden_profiles(ZERO, False), {p: 3*n for p, n in glued.items()})
        self.assertEqual(hidden_profiles(ZERO, True), glued)

    def test_A5A1_fixed_lattices_distinguish_momentum_from_oscillation(self):
        w = _weyl((0, 2, 3, 4, 5), True)
        powers = (_mul(w, w), _mul(_mul(w, w), w))
        bases = (
            ((1, 2, 2, 3, 2, 1), (1, 1, 1, 2, 1, 1)),
            ((1, 0, 0, 0, 1, 0), (0, 0, 1, 0, 0, 1)),
        )
        for u, basis, gram in zip(powers, bases, (((2, 1), (1, 2)), ((4, -2), (-2, 4))), strict=True):
            self.assertEqual(_rank(_difference(_unit(6), u)), 4)
            self.assertEqual(_mul(basis, u), list(basis))
            a, b = basis
            self.assertEqual(gcd(*(a[i]*b[j] - a[j]*b[i] for i, j in combinations(range(6), 2))), 1)
            self.assertEqual(tuple(tuple(_dot(_apply(x, E6), y) for y in basis) for x in basis), gram)

    def test_right_invariant_glue_preserves_all_432_left_candidates(self):
        actual = hidden_profiles(ZERO, True, right_glue=True)
        self.assertEqual(sum(actual.values()), 432)
        self.assertEqual(actual, hidden_profiles(ZERO, True))
