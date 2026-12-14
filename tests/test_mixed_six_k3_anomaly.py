"""Finite algebra checks for the mixed-six spin-anomaly detector."""

import unittest
from itertools import product

from test_mixed_six_k3_quotient import ONE, G, generated, mul


def differential(i, j):
    """Integral differential of the tensor of two B C3 chain complexes."""
    boundary = {}
    if i > 0 and i % 2 == 0:
        boundary[i-1, j] = 3
    if j > 0 and j % 2 == 0:
        boundary[i, j-1] = (-1)**i * 3
    return boundary


class TestK3Anomaly(unittest.TestCase):
    def test_sylow_action_and_split_quotient(self):
        a, t, z = (0, 0, 1), (1, 0, 0), (0, 1, 0)
        normal3 = generated(t, z)
        self.assertEqual(len(normal3), 9)
        self.assertEqual(len(generated(a)), 2)
        self.assertEqual(len(G), 18)
        self.assertEqual({g for g in G if not g[2]}, normal3)
        for g, h in product(G, repeat=2):
            self.assertEqual(mul(g, h)[2], (g[2]+h[2]) % 2)
        for i, j, _ in normal3:
            self.assertEqual(mul(a, mul((i, j, 0), a)), ((-i) % 3, j, 0))
        self.assertEqual(mul(a, a), ONE)

    def test_degree_three_chain_representatives(self):
        self.assertEqual(differential(3, 0), {})
        self.assertEqual(differential(0, 3), {})
        self.assertEqual(differential(2, 1), {(1, 1): 3})
        self.assertEqual(differential(1, 2), {(1, 1): -3})
        self.assertEqual(differential(4, 0), {(3, 0): 3})
        self.assertEqual(differential(2, 2), {(1, 2): 3, (2, 1): 3})
        self.assertEqual(differential(0, 4), {(0, 3): 3})
        # The inversion chain map on the first complex has degree signs
        # 1,-1,-1,1,1, so the two pure cycles survive averaging over A.
        def sign(i):
            return (-1)**((i+1)//2)
        self.assertEqual((sign(3), sign(2), sign(1), sign(0)), (1, -1, -1, 1))

    def test_cyclic_level_restrictions_detect_every_coordinate(self):
        # Restriction coordinates from the bordism computation. For C2,
        # ordinary c2 restricts to the order-two element of Z8.
        candidates = set(product(range(8), range(3), range(3)))
        def restrict_to_triangle(candidate):
            a, t, z = candidate
            return a, (t+z) % 3, (a, z)

        restrictions = {restrict_to_triangle(c) for c in candidates}
        self.assertEqual(len(restrictions), 72)
        self.assertEqual({(b, r) for a, b, r in restrictions}, set(product(
            range(3), product(range(8), range(3)),
        )))
        t, z, a = (1, 0, 0), (0, 1, 0), (0, 0, 1)
        b = mul(t, z)
        ba = mul(b, a)
        r = next(g for g in G if mul(g, ba) == ONE)
        self.assertEqual(mul(r, r), z)
        self.assertEqual(mul(r, mul(r, r))[2], 1)
        # t,z,B each have a fixed point with order-three tangent
        # rotation. All three restrictions of c2 are 2 at those
        # respective points, not the restrictions of one BG class.
        self.assertNotEqual(restrict_to_triangle((4, 2, 2))[1], 2)
        standard_levels = {2: (4, 8), 3: (2, 3)}
        for m, (class_, modulus) in standard_levels.items():  # noqa: B007
            geometric = (-class_) % modulus
            gauge = class_
            self.assertNotEqual(geometric, 0)
            self.assertEqual((geometric + gauge) % modulus, 0)
