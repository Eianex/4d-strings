"""Finite charge and lattice certificates for the mirror's A-model theta."""

import unittest
from fractions import Fraction
from itertools import product

from test_mixed_six_k3_quotient import ONE, G, generated, mul

A, T, Z = (0, 0, 1), (1, 0, 0), (0, 1, 0)
B = mul(T, Z)
R = next(g for g in G if mul(g, mul(B, A)) == ONE)


def er(x, y, modulus=6):
    """Eisenstein multiplication on pairs representing a+b*omega."""
    a, b = x
    c, d = y
    return ((a*c-b*d) % modulus, (a*d+b*c-b*d) % modulus)


def add(x, y):
    return tuple((a+b) % 6 for a, b in zip(x, y, strict=False))


def phases(g):
    """Eigenphases in sixths for t^i z^j A^k, with z=omega I."""
    i, j, k = g
    q = 2*j
    if not k:
        return ((q+2*i) % 6, (q-2*i) % 6, q)
    return (q, (q+3) % 6, (q+3) % 6)


class TestMirrorOriginTheta(unittest.TestCase):
    def test_projected_triple_has_age_one_and_single_orbit(self):
        def conjugate(g, x):
            gi = next(h for h in G if mul(g, h) == ONE)
            return mul(mul(g, x), gi)

        classes = [{conjugate(g, x) for g in G} for x in (R, B, A)]
        triples = {
            (r, b, a) for r, b, a in product(*classes) if mul(r, mul(b, a)) == ONE
        }
        orbit = {tuple(conjugate(g, x) for x in (R, B, A)) for g in G}
        self.assertEqual(len(orbit), 6)
        self.assertEqual(triples, orbit)
        self.assertTrue(all(len(generated(*triple)) == 18 for triple in triples))
        self.assertEqual([sorted(phases(g)) for g in (R, B, A)],
                         [[1, 1, 4], [0, 2, 4], [0, 3, 3]])
        self.assertEqual(Fraction(len(triples), len(G)), Fraction(1, 3))

    def test_ramified_labels_and_origin_lattice(self):
        # Coordinates have denominator 6; 1/pi=(2+omega)/3
        # and 1/pi^2=(1+omega)/3, for pi=1-omega.
        p, u_b, q2, origin = (4, 2), (2, 2), (3, 0), (0, 0)
        pi, omega, zeta = (1, -1), (0, 1), (1, 1)
        u_a = add(p, q2)
        def r(u):
            return er(zeta, u)

        def b(u):
            return add(er(omega, u), p)

        def a(u):
            return add(er((-1, 0), u), er((-1, 0), p))

        self.assertEqual(er(pi, u_b), p)
        self.assertEqual(er(pi, p), origin)
        self.assertEqual((r(origin), b(u_b), a(u_a)), (origin, u_b, u_a))
        self.assertNotEqual(er(omega, u_a), u_a)  # excludes the order-six point
        self.assertEqual(er(omega, p), p)         # spurious choice p is order six
        for u in product(range(6), repeat=2):
            self.assertEqual(r(b(a(u))), u)
        choices = set(product(range(6), repeat=2))
        self.assertEqual({lam for lam in choices if er(lam, u_b) == origin},
                         {(a, b) for a, b in choices if a % 3 == b % 3 == 0})
        self.assertEqual({lam for lam in choices if er(lam, q2) == origin},
                         {(a, b) for a, b in choices if a % 2 == b % 2 == 0})
        self.assertEqual({lam for lam in choices
                          if er(lam, u_b) == er(lam, u_a) == origin}, {origin})

    def test_first_theta_terms_and_no_odd_area(self):
        terms = {}
        for a, b in product(range(-4, 5), repeat=2):
            norm = a*a-a*b+b*b
            if norm <= 4:
                exponent = 2*norm  # degree on the cover is 36*norm; divide by 18
                terms[exponent] = terms.get(exponent, 0) + 1
        self.assertEqual(terms, {0: 1, 2: 6, 6: 6, 8: 6})
        self.assertEqual({k: Fraction(v, 3) for k, v in terms.items()},
                         {0: Fraction(1, 3), 2: 2, 6: 2, 8: 2})
