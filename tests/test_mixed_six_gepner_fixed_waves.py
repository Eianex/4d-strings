"""Eisenstein centre, Fourier blocks and the Fricke cancellation."""
import unittest
from fractions import Fraction as F
from itertools import product

from sympy import I, simplify, sqrt


def phase_coeff(phase):
    return ((1,0),(0,1),(-1,-1))[phase%3]


def fourier_coeffs(q):
    out=[]
    for k in range(3):
        terms=[phase_coeff(q[0]*j+q[1]*(j+k)+q[2]*(j-k)) for j in range(3)]
        out.append(tuple(map(sum,zip(*terms, strict=False))))
    return out


class TestFixedWaves(unittest.TestCase):
    def test_su3_centre_discriminants_and_b_gauge(self):
        for m1,m2,n1,n2 in product(range(3),repeat=4):
            pl=(m2+n2-n1,-m1-n1)
            pr=(m2-n2,-m1+n1-n2)
            centre=(m2-m1+n1+n2)%3
            self.assertEqual(sum(pl)%3,centre)
            self.assertEqual(sum(pr)%3,centre)
            # Exchange m1,n1, then shift rho by +1.
            m1p,m2p,n1p,n2p=n1,m2,m1,n2
            g1,g2=m1p+n2p,m2p-n1p
            self.assertEqual((g1+g2)%3,centre)
        z=(-1+I*sqrt(3))/2
        t=1+z
        self.assertEqual(simplify((1-z)*(1+t)/3),1)

    def test_fourier_projection_and_common_character_shift(self):
        for q in product(range(3),repeat=3):
            coeffs=fourier_coeffs(q)
            if sum(q)%3:
                self.assertEqual(coeffs,[(0,0)]*3)
            else:
                self.assertEqual(coeffs,[(3,0),tuple(3*x for x in phase_coeff(q[1]-q[2])),
                                        tuple(3*x for x in phase_coeff(q[2]-q[1]))])
            for b in range(3):
                self.assertEqual(fourier_coeffs(tuple((x+b)%3 for x in q)),coeffs)
        self.assertNotEqual(fourier_coeffs((1,2,0))[1],fourier_coeffs((1,2,0))[2])

    def test_fricke_point_and_derivative_bound(self):
        z=F(1,2)+I*sqrt(3)/6
        self.assertEqual(simplify(-1/(3*z)-(z-1)),0)
        self.assertNotEqual(simplify(-I*sqrt(3)*z),1)
        r=F(1,6)
        deriv_tail=6*(2/(1-r)**3-2-6*r-12*r*r)
        self.assertEqual(deriv_tail,F(92,125))
        self.assertLess(deriv_tail,6)

    def test_weighted_pair_block_bounds(self):
        from test_mixed_six_gepner_geometric_theta import shell
        self.assertEqual([len(shell(k,4)) for k in range(3)],[0,3,3])
        r=F(1,6)
        s2=r*(1+r)/(1-r)**3
        s3=r*(1+4*r+r*r)/(1-r)**4
        self.assertLess((s2+s3)/r-2-12*r-36*r*r,1)
        # Signs of Theta0-Theta1 for balanced degree 2 or 4.
        self.assertLess(2*9*r*r*F(7,6),F(13,15))


if __name__=="__main__":
    unittest.main()
