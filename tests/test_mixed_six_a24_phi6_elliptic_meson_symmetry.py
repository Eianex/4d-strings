"""Exact residual-symmetry test for full-rank elliptic meson matrices."""

import unittest
from collections import Counter

from sympy import expand, symbols

from test_mixed_six_a24_phi6_elliptic_discrete_fi import pure
from test_mixed_six_a24_phi6_elliptic_light import colored_mass_rows, residual


def character(row, sign):
    k, q = row
    x, u = (sign * n for n in residual(q))
    z = sign * pure(k, q)
    assert (z + x) % 6 == 0
    assert (u + 1) % 11 == 0
    return int(x), int((u + 1) // 11)


class TestA24EllipticMesonSymmetry(unittest.TestCase):
    def test_intertwiner_characters_and_heavy_pairs(self):
        edges, left, right, _ = colored_mass_rows()
        chars = []
        for side, sign in ((left, 1), (right, -1)):
            table = Counter()
            for row, m in side.items():
                table[character(row, sign)] += int(m)
            chars.append(table)
        lchars, rchars = chars
        self.assertEqual(lchars, {(0, 1): 4, (0, 0): 3, (0, -1): 1, (-1, 0): 1, (1, -1): 1})
        self.assertEqual(rchars, {(0, 1): 2, (0, 0): 5, (0, -1): 1, (-1, 1): 1, (1, 0): 1})
        for lrow, rrow in edges:
            self.assertEqual(character(lrow, 1), character(rrow, -1))
        a, b = symbols("A B", nonzero=True)
        trace = sum((lchars[x, v] - rchars[x, v]) * a**x * b**v
                    for x, v in lchars.keys() | rchars.keys())
        self.assertEqual(expand(trace - (b - 1) * (2 - 1 / a - a / b)), 0)
        self.assertEqual(sum((lchars & rchars).values()), 6)
        steps = Counter()
        for x in (-1, 0, 1):
            lv = sorted(v for xx, v in lchars.elements() if xx == x)
            rv = sorted(v for xx, v in rchars.elements() if xx == x)
            steps.update(lv[i] - v for i, v in enumerate(rv))
            self.assertEqual(len(lv), len(rv))
        self.assertEqual(steps, {-1: 2, 0: 6, 1: 2})
