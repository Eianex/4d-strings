"""Finite integral-glue certificate for every marked order-three direction."""
import unittest
from functools import cache
from itertools import product

from sympy import Matrix, eye, zeros
from sympy import Rational as R

from test_mixed_six_a24_cusp import G
from test_mixed_six_a24_one_cycle_discs import BUDGET, chmat, fiber, triples
from test_mixed_six_a24_one_cycle_gap import data
from test_mixed_six_a24_one_cycle_locus import fixed_norm

ALPHA_BASIS = (((1, -1), (0, 0)), ((2, 1), (0, 0)))
BETA_BASIS = (((0, 0), (1, 0)), ((0, 0), (0, 1)))
K_MOD2 = {(1, 0): 0, (1, 1): 2, (0, 1): 4}


def conj(c):
    a, b = c
    return (a-b, -b)


def norm(c):
    a, b = c
    return a*a + b*b - a*b


def phi3(x, y, u, v):
    return Matrix([x, y, -x-y]*2 + [0]*19 + [u, v, -u-v] + [0]*4)


@cache
def frames():
    g, L, _, _, p = data()
    orig = phi3(R(1, 6), R(1, 6), 0, 0)
    root = phi3(0, 0, 1, -1)
    w = orig.row_join(g*orig)
    a = root.row_join(g*root)
    S = w.row_join(a)
    dual = (S.T*G*S).inv()*S.T*G
    linv = (L.T*L).inv()*L.T
    p6 = L*p[3]*linv
    return g, L, w, a, dual, linv, p6


def transform(alpha, beta, k):
    g, L, w, a, dual, _, p6 = frames()
    x = w*Matrix(alpha) + a*Matrix(beta)
    y = 6*w*Matrix(conj(beta)) + a*Matrix(conj(alpha))
    target = x.row_join(g*x).row_join(y.row_join(g*y))
    return eye(32) + (target-w.row_join(a))*dual + (g**k-eye(32))*p6


class TestA24Phi3Duality(unittest.TestCase):
    def test_common_fiber_and_hermitian_form(self):
        g, L, w, a, dual, linv, _ = frames()
        for _, _, q in triples():
            self.assertEqual(fiber(3, q),
                             ((R(1, 6), R(1, 6), 0, 0), Matrix.diag(R(1, 2), R(1, 2), 1, 1)))
            self.assertEqual(BUDGET[3]-fixed_norm(q), R(1, 3))
        # a,ga form a basis for the entire right A2 root lattice.
        self.assertIn(a[25:27, :].det(), (-1, 1))
        self.assertEqual(w.T*G*w, Matrix([[2, -1], [-1, 2]])/6)
        self.assertEqual(a.T*G*a, -Matrix([[2, -1], [-1, 2]]))
        self.assertEqual(w.T*G*a, zeros(2))
        for B in (w,a):
            self.assertEqual(g*B, B*Matrix([[0,-1],[1,-1]]))
        self.assertEqual(w[:2, :], Matrix([[1,-2],[1,1]])/6)
        self.assertEqual(w[:2, :]*Matrix([[1,2],[-1,1]]), eye(2)/2)

    def test_one_integral_gluing_rule_for_the_entire_affine_fiber(self):
        g, L, w, a, dual, linv, p6 = frames()
        M0 = transform((1, 0), (0, 0), 0)
        self.assertEqual(M0, eye(32))
        for (x,y),(u,v) in (*ALPHA_BASIS, *BETA_BASIS):
            diff = transform((1+2*x,2*y),(2*u,2*v),0)-M0
            self.assertTrue(all(z.q == 1 for z in linv*diff*L))
        for i,j,u,v in product(range(2),repeat=4):
            alpha = (1+i+2*j,j-i)
            parity = tuple(t%2 for t in alpha)
            if parity == (0,0):  # incompatible with the norm equation
                continue
            M = transform(alpha,(u,v),K_MOD2[parity])
            self.assertTrue(all(z.q == 1 for z in linv*M*L))
            if parity != (1,0):
                self.assertFalse(all(z.q == 1 for z in linv*transform(alpha,(u,v),0)*L))

    def test_nearest_examples_verify_all_three_residue_cases(self):
        g, L, w, a, dual, linv, p6 = frames()
        for x,y in ((R(-5,6),R(1,6)),(R(-5,6),R(2,3)),(R(2,3),R(1,6))):
            alpha = (2*x+4*y, 2*(y-x))
            self.assertEqual(norm(alpha),7)
            beta = tuple(a[25:27,:].inv()*Matrix([-1,0]))
            self.assertEqual(norm(beta),1)
            M = transform(alpha,beta,K_MOD2[tuple(t%2 for t in alpha)])
            self.assertEqual(M*w[:,0], phi3(x,y,-1,0))
            self.assertEqual(M.T*G*M,G)
            self.assertEqual(M*g,g*M)
            U = linv*M*L
            self.assertEqual(L*U,M*L)
            self.assertTrue(all(z.q == 1 for z in U))
            self.assertEqual(U.det(),1)
            self.assertEqual(chmat(M*L), chmat(L))
            self.assertEqual(M*L*data()[4][0], L*data()[4][0])
        self.assertEqual({tuple(t%2 for t in (2*x+4*y,2*(y-x))) for x,y in
                          ((R(-5,6),R(1,6)),(R(-5,6),R(2,3)),(R(2,3),R(1,6)))},
                         set(K_MOD2))


if __name__ == "__main__":
    unittest.main()
