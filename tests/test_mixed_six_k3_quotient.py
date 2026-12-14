"""Exact subgroup and commuting-pair census for the Mukai K3 quotient."""

import unittest
from collections import Counter
from itertools import product

# (t exponent, central z exponent, reflection exponent); A t A = t^-1.
G = tuple(product(range(3), range(3), range(2)))
ONE = (0, 0, 0)
EULER = {1: 24, 2: 8, 3: 6, 6: 2}


def mul(g, h):
    i, j, k = g
    x, y, z = h
    return ((i + (-1)**k*x) % 3, (j+y) % 3, (k+z) % 2)


def generated(*generators):
    subgroup = {ONE}
    frontier = [ONE]
    while frontier:
        a = frontier.pop()
        for b in generators:
            c = mul(a, b)
            if c not in subgroup:
                subgroup.add(c)
                frontier.append(c)
    return frozenset(subgroup)


CYCLIC = {generated(x) for x in G}
ORDER = {g: len(generated(g)) for g in G}


def fixed_euler(g, h):
    subgroup = generated(g, h)
    return EULER[len(subgroup)] if subgroup in CYCLIC else 0


class TestK3Quotient(unittest.TestCase):
    def test_orders_and_singular_orbits(self):
        self.assertEqual(Counter(ORDER.values()), {1: 1, 2: 3, 3: 8, 6: 6})
        self.assertEqual(Counter(map(len, CYCLIC)), {1: 1, 2: 3, 3: 4, 6: 3})
        # At a point with stabilizer H there is one subgroup K of
        # each order m dividing |H|. All stabilizers are cyclic.
        exact_points = {}
        for m in (6, 3, 2):
            incidences = sum(EULER[m] for H in CYCLIC if len(H) == m)
            exact_points[m] = incidences - sum(
                count for M, count in exact_points.items() if M % m == 0
            )
        self.assertEqual(exact_points, {6: 6, 3: 18, 2: 18})
        orbits = {}
        for m, n in exact_points.items():
            orbits[m], remainder = divmod(n, len(G)//m)
            self.assertEqual(remainder, 0)
        self.assertEqual(orbits, {6: 2, 3: 3, 2: 2})
        coarse_euler = sum(EULER[ORDER[g]] for g in G)//len(G)
        self.assertEqual(coarse_euler, 6)
        self.assertEqual(coarse_euler + sum((m-1)*n for m, n in orbits.items()), 24)

    def test_centralizer_projected_index_and_modular_permutations(self):
        inverses = {g: next(h for h in G if mul(g, h) == ONE) for g in G}
        classes = {
            frozenset(mul(mul(x, g), inverses[x]) for x in G) for g in G
        }
        signatures = Counter()
        for cls in classes:
            g = min(cls)
            cent = [h for h in G if mul(g, h) == mul(h, g)]
            values = [fixed_euler(g, h) for h in cent]
            proj, remainder = divmod(sum(values), len(cent))
            self.assertEqual(remainder, 0)
            signatures[ORDER[g], len(cent), proj] += 1
        self.assertEqual(signatures, {
            (1, 18, 6): 1, (2, 6, 4): 1, (3, 9, 2): 3,
            (3, 18, 2): 2, (6, 6, 2): 2,
        })
        euler_sum = 0
        for g, h in product(G, repeat=2):
            if mul(g, h) == mul(h, g):
                value = fixed_euler(g, h)
                self.assertEqual(value, fixed_euler(h, inverses[g]))
                self.assertEqual(value, fixed_euler(g, mul(g, h)))
                euler_sum += value
        self.assertEqual(euler_sum, 18*24)
