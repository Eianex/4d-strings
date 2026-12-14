"""Exact lattice inputs to the uniform A24 one-cycle Narain gap."""
import unittest
from functools import lru_cache
from math import gcd, lcm

from sympy import diag, eye, zeros

from test_mixed_six_a24_cusp import G, gamma, right_rotation, unit

ORDERS = (1, 2, 3, 6)
COEFFICIENTS = (
    (1, 1, 1, 1, 1, 1),
    (1, -1, 1, -1, 1, -1),
    (2, -1, -1, 2, -1, -1),
    (2, 1, -1, -2, -1, 1),
)


@lru_cache(maxsize=1)
def data():
    cycle = eye(25)
    for i in range(6):
        cycle[i, i] = 0
        cycle[(i + 1) % 6, i] = 1
    right = right_rotation()
    g = diag(cycle, right)
    basis = gamma()
    b = basis.T * G * basis
    u = (basis.T * basis).inv() * basis.T * g * basis
    powers = tuple(u**j for j in range(6))
    p = tuple(
        sum((c * v for c, v in zip(row, powers, strict=False)), zeros(28)) / 6 for row in COEFFICIENTS  # noqa: E501
    )
    return g, basis, b, u, p


class TestOneCycleGap(unittest.TestCase):
    def test_exact_glued_action_and_orthogonal_projectors(self):
        g, basis, b, u, p = data()
        self.assertEqual(g * basis, basis * u)
        self.assertTrue(all(x.q == 1 for x in u))
        self.assertEqual(u**6, eye(28))
        self.assertEqual(u.T * b * u, b)
        self.assertEqual(b.det(), 1)
        self.assertTrue(all(x.q == 1 for x in b))
        self.assertTrue(all(b[i, i] % 2 == 0 for i in range(28)))
        self.assertEqual(sum(p, zeros(28)), eye(28))
        self.assertEqual(tuple(a.rank() for a in p), (17, 3, 4, 4))
        for i, a in enumerate(p):
            self.assertEqual(a.T * b, b * a)
            self.assertTrue(all(x.q == 1 for x in 6 * a))
            for j, c in enumerate(p):
                self.assertEqual(a * c, a if i == j else zeros(28))

    def test_quadratic_forms_in_the_three_indefinite_blocks(self):
        g, basis, _, _, p = data()
        self.assertEqual((basis * p[0])[25:, :], zeros(7, 28))
        left = [unit(25, i) for i in range(6)]
        right = [unit(7, i) for i in range(7)]
        le = [left[0]-left[1], left[1]-left[2]]
        le_signed = [left[0]+left[1], -left[1]-left[2]]
        a2 = [right[0]-right[1], right[1]-right[2]]
        # Rotate the signed triple to an ordinary sum-zero plane by (1,-1,1).
        d4 = [right[3]+right[4], -right[4]-right[5]]
        hermitian = a2[0].row_join(a2[1])
        q = hermitian.T * hermitian
        for order, rows, rr in ((3, [v + g[:25, :25]**3 * v for v in le], a2),
                                (6, [v - g[:25, :25]**3 * v for v in le_signed], d4)):
            l = rows[0].row_join(rows[1])  # noqa: E741
            r = rr[0].row_join(rr[1])
            self.assertEqual((g[:25, :25]**2 + (1 if order == 3 else -1)*g[:25, :25]
                              + eye(25)) * l, zeros(25, 2))
            self.assertEqual((g[25:, 25:]**2 + (1 if order == 3 else -1)*g[25:, 25:]
                              + eye(7)) * r, zeros(7, 2))
            self.assertEqual(l.T * l, 2*q)
            self.assertEqual(r.T * r, q)
        ls = sum(((-1)**i*v for i, v in enumerate(left)), zeros(25, 1))
        rs = (right[3]-right[4]+right[5]).row_join(right[6])
        self.assertEqual(g[:25, :25]*ls, -ls)
        self.assertEqual(g[25:, 25:]*rs, -rs)
        self.assertEqual((ls.T*ls)[0], 6)
        self.assertEqual(rs.T*rs, diag(3, 1))
        self.assertEqual([(x, y) for x in range(2) for y in range(2)
                          if (x*x-x*y+y*y) % 2 == 0], [(0, 0)])
        self.assertEqual([(a, x) for a in range(3) for x in range(3)
                          if (2*a*a-x*x) % 3 == 0], [(0, 0)])

    def test_norm_ideals_and_fixed_subspaces_for_twisted_momenta(self):
        _, _, b, u, p = data()
        ideals = []
        for a in p:
            m = b*a
            coeffs = [m[i, i] for i in range(28)]
            coeffs.extend(2*m[i, j] for i in range(28) for j in range(i))
            d = lcm(*(x.q for x in coeffs))
            self.assertEqual(gcd(*(int(x*d) for x in coeffs)), 1)
            ideals.append(d)
        self.assertEqual(ideals, [6, 6, 3, 3])
        self.assertEqual(tuple(sum(a.rank() for d, a in zip(ORDERS, p, strict=False) if k % d == 0)
                               for k in range(6)), (28, 17, 20, 21, 20, 17))
        for k in range(6):
            order = 6//gcd(k, 6)
            average = sum((u**(j*k % 6) for j in range(order)), zeros(28))/order
            self.assertEqual(average, sum((a for d, a in zip(ORDERS, p, strict=False) if k % d == 0),  # noqa: E501
                                          zeros(28)))


if __name__ == "__main__":
    unittest.main()
