"""Parity lower bounds on a half-mode and the primitive cyclotomic block."""
import unittest
from fractions import Fraction as F
from itertools import product

from sympy import Matrix, eye, zeros


def nearest_squared(j, parity):
    t = F(j,5)+F(parity,2)
    return min((n+t)**2 for n in range(-2,2))


def mixed_pair_squared(j):
    a=F(j,5)
    b=a+F(1,2)
    # Any distant integer has square > 2 and cannot improve the minimum.
    return min((n+a)**2+(m+b)**2 for n,m in product(range(-3,4),repeat=2)
               if abs(n+a-m-b)==F(3,2))


def ordinary_bound(j, even, odd):
    return mixed_pair_squared(j)+(even-1)*nearest_squared(j,0)+(odd-1)*nearest_squared(j,1)


def paired_bound(j, even, odd):
    return F(9,8)+even*nearest_squared(j,0)+odd*nearest_squared(j,1)


class TestParityBound(unittest.TestCase):
    def test_exact_costs_in_all_niemeier_cosets(self):
        M=[mixed_pair_squared(j) for j in range(5)]
        self.assertEqual(M,[F(5,4),F(113,100),F(117,100),F(117,100),F(113,100)])
        for j in range(5):
            self.assertGreater(min(ordinary_bound(j,19-o,o) for o in range(6,14)),2)
            self.assertGreater(min(paired_bound(j,19-o,o) for o in range(6,14)),2)
        self.assertEqual([min(ordinary_bound(j,19-o,o) for o in range(6,14))
                          for j in range(5)],
                         [F(5,2),F(103,50),F(209,100),F(209,100),F(103,50)])

    def test_integer_thresholds_and_twist_weight(self):
        self.assertEqual([tuple(o for o in range(1,19) if ordinary_bound(j,19-o,o)<=2)
                          for j in range(5)],
                         [(1,2,3,4),(1,2,3,4),(14,15,16,17,18),
                          (14,15,16,17,18),(1,2,3,4)])
        self.assertEqual([tuple(o for o in range(20) if paired_bound(j,19-o,o)<=2)
                          for j in range(5)],
                         [(0,1,2,3),(0,1,2),(15,16,17,18,19),
                          (15,16,17,18,19),(0,1,2)])
        self.assertEqual(F(3,2)**2/4-F(1,16),F(1,2))

    def test_single_primitive_cycle_ratio_is_not_a_norm(self):
        R=Matrix([[0,0,-1],[1,0,0],[0,1,0]])
        # Invariant plane perpendicular to the -1 axis (1,-1,1).
        A=Matrix([[1,0],[1,1],[0,1]])
        U=Matrix.vstack(A,-A)
        self.assertEqual((R**2-R+eye(3))*A,zeros(3,2))
        self.assertEqual(U.T*U,2*A.T*A)
        r=A.gauss_jordan_solve(R*A)[0]
        self.assertEqual(r.T*A.T*A*r,A.T*A)
        # In the Eisenstein basis every centralizer is a multiplication;
        # its norm is a²-ab+b². Modulo 2 this is zero only for both even.
        self.assertEqual([(a,b) for a,b in product(range(2),repeat=2)
                          if (a*a-a*b+b*b)%2==0],[(0,0)])


if __name__=="__main__":
    unittest.main()
