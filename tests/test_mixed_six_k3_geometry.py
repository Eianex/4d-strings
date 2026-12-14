"""Exact monomial matrices (phases in sixth roots) for the Mukai K3 triple."""

import itertools
import unittest

# (input coordinate, exponent of exp(2 pi i/6)) for each output coordinate.
I = tuple((j, 0) for j in range(5))  # noqa: E741
A = ((1, 0), (0, 0), (2, 0), (3, 0), (4, 3))
B = ((0, 2), (1, 4), (2, 2), (3, 4), (4, 0))
Q = ((0, 1), (2, 3), (4, 4))
P = tuple((j, j, j) for j in range(4))


def mul(x, y):
    return tuple((y[j][0], (a + y[j][1]) % 6) for j, a in x)


def power(x, n):
    z = I
    for _ in range(n):
        z = mul(z, x)
    return z


def order(x):
    return next(n for n in range(1, 7) if power(x, n) == I)


def projective_key(x):
    return tuple((j, (a - x[0][1]) % 6) for j, a in x)


def substitute(poly, x):
    return sorted(
        (tuple(sorted(x[j][0] for j in term)), sum(x[j][1] for j in term) % 6)
        for term in poly
    )


class TestK3MixedSix(unittest.TestCase):
    def test_orders_residue_and_group(self):
        r = power(mul(B, A), 5)
        self.assertEqual(tuple(map(order, (r, B, A))), (6, 3, 2))
        self.assertEqual(mul(r, mul(B, A)), I)
        self.assertNotEqual(projective_key(mul(B, A)), projective_key(mul(A, B)))
        t = mul(mul(A, B), mul(A, power(B, 2)))
        self.assertEqual(order(t), 3)
        self.assertEqual(mul(mul(A, t), A), power(t, 2))
        z = mul(power(t, 2), B)
        self.assertEqual(order(z), 3)
        self.assertEqual(mul(A, z), mul(z, A))
        self.assertEqual(mul(t, z), mul(z, t))
        elements = {
            projective_key(mul(power(t, i), mul(power(z, j), power(A, k))))
            for i, j, k in itertools.product(range(3), range(3), range(2))
        }
        self.assertEqual(len(elements), 18)
        for g in (r, B, A):
            for form in (P, Q):
                self.assertEqual(substitute(form, g), sorted((term, 0) for term in form))
            inv = sum(g[i][0] > g[j][0] for i in range(5) for j in range(i + 1, 5))
            self.assertEqual((3 * inv + sum(p for _, p in g)) % 6, 0)

    def test_no_common_projective_eigenpoint_on_surface(self):
        # A-stable supports within each B eigenline/plane can only lie on
        # individual axes 2, 3 and 4 (indices 0-based).
        allowed = set()
        for phase in (0, 2, 4):
            support = {j for j, p in B if p == phase}
            allowed.update(j for j in support if A[j][0] in support)
        self.assertEqual(allowed, {2, 3, 4})
        for j in allowed:
            self.assertTrue(any(term == (j,) * len(term) for term in P + Q))

    def test_isotropy_degree_residues_and_hopf(self):
        r_inv = mul(B, A)
        # Its 2x2 exchanged block has squared phase 1; outside the
        # block the signs/phases are diagonal. The +1 eigenspace
        # uses only the first pair and has Q != 0; the -1 eigenspace
        # allows x5 and meets Q. The order-three axes fail P.
        self.assertEqual(power(r_inv, 2)[:2], I[:2])
        self.assertEqual(r_inv[4], (4, 3))
        self.assertEqual({phase for _, phase in r_inv[2:4]}, {2, 4})
        self.assertEqual({phase for _, phase in B[:4]}, {2, 4})
        self.assertEqual(power(A, 2), I)
        for primitive6, primitive3 in itertools.product((1, 5), (1, 2)):
            k6 = (-3 * primitive6) % 6
            k3 = {(-target_phase * primitive3) % 3 for target_phase in (1, 2)}
            degrees = {(3*k6 + 6*j + 9*k) % 18 for j in k3 for k in (0, 1)}
            self.assertEqual(degrees, {3, 6, 12, 15})
            self.assertTrue(all(d % 3 == 0 and d % 9 != 0 for d in degrees))
            self.assertNotEqual((2 * primitive6) % 6, 0)
