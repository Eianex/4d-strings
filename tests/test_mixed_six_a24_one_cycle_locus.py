"""Exact transverse mass/charge data for the one-cycle A24 Yukawa."""
import unittest
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product

from test_mixed_six_a24_one_cycle_fi import ch
from test_mixed_six_a24_one_cycle_yukawa import RIGHT, SHIFT, A, P, Q
from test_mixed_six_a24_projected_index import dot
from test_mixed_six_a24_spectator_shift import grade, projected

# The first row in each pair lists the real-space fixed averages.
# The other row gives the blocks rotated to measure those averages.
AVERAGES = {1: (tuple(range(6)),), 2: ((0, 1, 2), (3, 4, 5)),
            3: ((0, 1), (2, 3), (4, 5))}
ROTATED = {2: ((0, 3), (1, 4), (2, 5)), 3: ((0, 2, 4), (1, 3, 5))}


def orbit(p, k):
    blocks = ROTATED[k]
    weights = (sorted(set(permutations(p[i] for i in block))) for block in blocks)
    for assignment in product(*weights):
        row = list(p)
        for block, vals in zip(blocks, assignment, strict=False):
            for i, x in zip(block, vals, strict=False):
                row[i] = x
        yield tuple(row)


def label(p, k):
    sums = tuple(sum(p[i] for i in block) for block in AVERAGES[k])
    r = len(AVERAGES[k][0])
    norm = r * sum((F(x, r) - F(sum(sums), 6)) ** 2 for x in sums) / 3600
    return grade(p, AVERAGES[k]), norm


@cache
def census(k):
    # Trace the rotated projector in the toral projected basis.
    out = (Counter(), Counter())
    for p, vs in projected(SHIFT, -k).items():
        if not vs:
            continue
        rows = (p,) if k == 1 else tuple(orbit(p, k))
        for _, spin in vs:
            table = out[spin[0] > 0]
            for t in rows:
                table[ch(p), *label(t, k)] += F(1, len(rows))
    return out


def charges(k, degree, neutral=False):
    tally = Counter()
    for (q, g, n), m in census(k)[0].items():
        if g == degree and (not neutral or n == 0):
            tally[q] += m
    return tally


def right_twist(k):
    angles = (F(k, 3) % 1, F(k, 6) % 1, F(k, 2) % 1)
    return sum(a * (1 - a) for a in angles) / 2


def fixed_norm(q):
    # q consists of the cycle sum, 13 ordinary sites and 3 pair differences,
    # all in units of 1/60. The three spectator pair means are equal.
    cycle, rest, d = q[0], q[1:14], q[14:]
    return (F(cycle**2, 6) + sum(x*x for x in rest)
            + F(sum(q[:14])**2, 6) + F(sum(x*x for x in d), 2)) / 3600


class TestOneCycleMassLocus(unittest.TestCase):
    def test_right_grounds_and_exact_marked_charge_norms(self):
        for k, r in enumerate(RIGHT, 1):
            self.assertEqual(F(dot(r, r), 72), right_twist(k))
            for states in projected(SHIFT, -k).values():
                for v, s in states:
                    self.assertEqual(dot(v, v) / 2, right_twist(k))
                    self.assertEqual((dot(v, v) + dot(s, s)) / 2, F(1, 2))
        self.assertEqual(label(P, 1), (F(1, 6), 0))
        self.assertEqual([label(t, 2) for t in orbit(Q, 2)], [(F(1, 3), F(1, 6))] * 2)
        self.assertEqual([label(t, 3) for t in orbit(A, 3)], [(F(1, 2), F(1, 3))] * 3)
        self.assertEqual(charges(2, F(1, 3), True)[ch(Q)], 0)

    def test_minuscule_weight_support_and_integer_projector_ranks(self):
        for k in (2, 3):
            for p, vs in projected(SHIFT, -k).items():
                if not vs:
                    continue
                for block in ROTATED[k]:
                    differences = {p[i] - p[j] for i in block for j in block}
                    self.assertLessEqual(max(differences), 60)
                    self.assertTrue(all(x % 60 == 0 for x in differences))
                self.assertEqual({dot(t, t) for t in orbit(p, k)}, {7200})
        for k in (1, 2, 3):
            self.assertTrue(all(n.denominator == 1
                                for table in census(k) for n in table.values()))

    def test_no_other_marked_cubic_from_the_nearby_massless_spaces(self):
        p = charges(1, F(1, 6))
        q = charges(2, F(1, 3), True)
        a = charges(3, F(1, 2))
        self.assertFalse(charges(3, F(1, 2), True))
        self.assertEqual([(len(c), sum(c.values())) for c in (p, q, a)],
                         [(19, 19), (3, 3), (2, 12)])
        residual = [tuple(u+v+w for u, v, w in zip(x[14:], y[14:], z[14:], strict=False))
                    for x, y, z in product(p, q, a)
                    if all(u+v+w == 0 for u, v, w in zip(x[:14], y[:14], z[:14], strict=False))]
        self.assertEqual(len(residual), 9)
        self.assertTrue(all(any(v[:2]) for v in residual))
        for k, total, kept in ((2, (34, 56), (19, 41)), (3, (133, 133), (21, 21))):
            self.assertEqual(tuple(sum(t.values()) for t in census(k)), total)
            self.assertEqual(tuple(sum(n for (*_, norm), n in t.items() if not norm)
                                   for t in census(k)), kept)


    def test_persistent_third_quantum_cannot_couple_at_any_compatible_metric(self):
        for k, p, bound in ((1, P, F(85, 72)), (2, Q, F(8, 9)), (3, A, F(5, 8))):
            degree, norm = label(p, k)
            # h_L=1: oscillator vacuum + marked grade + fixed momentum.
            self.assertEqual(fixed_norm(ch(p)) + norm, bound)
        p = charges(1, F(1, 6))
        q = charges(2, F(1, 3), True)
        required = {tuple(-u-v for u, v in zip(x, y, strict=False)) for x, y in product(p, q)}
        self.assertEqual(len(required), 57)
        budgets = Counter(F(5, 8) - fixed_norm(z) for z in required)
        self.assertEqual(budgets, {F(-1, 3): 3, F(-2, 3): 13, F(-1): 1,
                                  F(-4, 3): 17, F(-5, 3): 7, F(-2): 4,
                                  F(-7, 3): 8, F(-8, 3): 4})


if __name__ == "__main__":
    unittest.main()
