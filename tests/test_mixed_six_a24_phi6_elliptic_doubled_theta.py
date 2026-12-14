"""Arithmetic for the geometric doubling of the elliptic two-primary link."""

import unittest
from collections import Counter
from functools import cache
from itertools import product
from math import factorial

from sympy import I, Matrix, diag, eye, simplify, sqrt
from sympy import Rational as R

from test_mixed_six_a24_cusp import G
from test_mixed_six_a24_phi6_chiral_graph import chiral
from test_mixed_six_a24_phi6_complement import atlas, cartan, coordinates, gram, smith


@cache
def doubled_control():
    g, lattice, _, pl, pr, (_, right_three, n) = chiral()
    _, _, _, _, _, p3, _ = cartan(1)
    x = p3 - right_three
    m = atlas(x+n, lattice)
    u = Matrix([[0, 1, 1, 0], [-1, 1, 0, 1], [0, 0, -1, 0], [-1, 0, 0, 0]])
    assert u.det() == 1
    m = m*u
    h = gram(m)
    e = m.T*G*(pl-pr)*m
    turn = coordinates(m, g*m)
    b = h*(turn**2-turn**-2)/2
    return lattice, m, x, n, h, e, turn, b


def zeros_mod_three(m):
    return all(x % 3 == 0 for x in m)


class TestA24EllipticDoubledTheta(unittest.TestCase):
    def test_triality_gluing_and_invariant_B_field(self):
        lattice, m, x, n, h, e, g, b = doubled_control()
        xlat, nlat = atlas(x, lattice), atlas(n, lattice)
        self.assertEqual(smith(coordinates(m, xlat.row_join(nlat))), (4, [2, 2]))
        self.assertEqual(smith(h), (4, [3, 3]))
        other = atlas(eye(x.rows)-x-n, lattice)
        self.assertEqual(abs(coordinates(lattice, m.row_join(other)).det()), 9)
        for t in product((0, 1), repeat=2):
            matches = []
            for u in product((0, 1), repeat=2):
                vec = (xlat*Matrix(t)+nlat*Matrix(u))/2
                if all(y.q == 1 for y in coordinates(m, vec)):
                    matches.append(u)
            self.assertEqual(matches, [(t[0], (t[0]+t[1]) % 2)])
        a2 = Matrix([[2, -1], [-1, 2]])
        self.assertEqual(e, diag(a2, a2))
        self.assertEqual(g.T*e*g, e)
        self.assertEqual(g.T*h*g, h)
        self.assertEqual(g**2 + g**-2, -eye(4))
        self.assertEqual(b.T, -b)
        self.assertEqual(g.T*b*g, b)
        self.assertTrue(all(y.q == 1 for y in b-h/2))
        self.assertTrue(all(y.q == 1 for y in coordinates(m, xlat).T*b*coordinates(m, xlat)/3))
        self.assertTrue(all(y.q == 1 for y in coordinates(m, nlat).T*b*coordinates(m, nlat)/3))

    def test_closure_area_and_B_phase_for_the_period_lattice(self):
        *_, e, g, b = doubled_control()
        ident = eye(4)
        # f2=(I+g)f4-g*f1. The complete period set is (I-g²)^(-1)M:
        # (I-g^-1)(f2-f1) differs from (I-g²)(f4-f1) by -g^-1.
        self.assertEqual((ident-g**-1)*(ident+g), -g**-1*(ident-g**2))
        inv_period = (ident-g**2).inv()
        self.assertEqual(inv_period.T*e*inv_period, e/3)
        bg = b*(ident+g)
        self.assertEqual((bg+bg.T)/2, 3*e/4)
        self.assertEqual(inv_period.T*(bg+bg.T)*inv_period/2, e/4)

    def test_control_fourier_characters(self):
        *_, g, _ = doubled_control()
        ident = eye(4)
        cx = Matrix([[1, 1, 1, 1]])
        cn = Matrix([[1, 1, -1, -1]])
        self.assertEqual(smith(ident-g**-1), (4, [3]))
        self.assertEqual(smith(ident-g**2), (4, [3, 3]))
        self.assertTrue(zeros_mod_three(cx*(ident-g**-1)))
        self.assertTrue(zeros_mod_three(cn*(ident-g**2)))
        self.assertTrue(zeros_mod_three(cx*g-cx))
        self.assertTrue(zeros_mod_three(cn*g+cn))
        # The two k4 characters are independent, since there are nine pairs.
        images = {tuple(x % 3 for x in cx.col_join(cn)*Matrix(v))
                  for v in product(range(3), repeat=4)}
        self.assertEqual(len(images), 9)
        # f4=f1+(I-g²)^-1 w, so its label is h*t1+w.
        h = (ident-g**2)*(ident-g**-1).inv()
        self.assertTrue(zeros_mod_three(cx*h-cx))
        self.assertTrue(zeros_mod_three(cn*h))
        self.assertTrue(zeros_mod_three(-cx*g**-1+cx))

    def test_exact_theta_multiplier_and_twined_tail(self):
        tau = R(1, 2)+I/(2*sqrt(3))
        self.assertEqual(simplify(-1/(3*(tau-1))-tau), 0)
        self.assertEqual(simplify(-I*sqrt(3)*(tau-1)), (1+sqrt(3)*I)/2)
        a2 = Matrix([[2, -1], [-1, 2]])
        u = diag(1, -1)
        self.assertEqual(3*a2.inv(), u*a2*u)
        leading = Counter((a+b) % 3 for a, b in product(range(-1, 2), repeat=2)
                          if a*a+b*b-a*b == 1)
        self.assertEqual(leading, {1: 3, 2: 3})
        # pi/sqrt(3) > 9/5. Prove the exponential at 9/5 is larger than 6.
        self.assertGreater(sum(R(9, 5)**n/factorial(n) for n in range(7)), 6)
        q_upper = R(1, 6)
        self.assertEqual(6*q_upper*(q_upper/(1-q_upper)**2-q_upper), R(11, 150))
