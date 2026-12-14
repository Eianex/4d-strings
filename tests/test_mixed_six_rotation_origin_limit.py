"""Exact periods and volume powers of the geometric K origin corner."""

from itertools import product
from unittest import TestCase

from test_mixed_six_e6_central_three_cusp import det, gram
from test_mixed_six_e6_central_three_cusp_yukawa import powmat, sub
from test_mixed_six_peer_controls import _apply, _diag, _dot, _mul, _rank, _unit

A3 = ((0,1),(-1,-1))
A6 = ((0,1),(-1,1))
G6 = ((2,1),(1,2))


def col(a, b):
    return _apply(a, list(zip(*b, strict=False)))


class RotationOriginLimit(TestCase):
    def test_commutator_periods_in_the_mobile_plane(self):
        # Column convention for composing affine transformations; A6 stores
        # row action. With third shift zero, a+Ab=0 and b=(1-B)v.
        a = list(zip(*A6, strict=False))
        b = powmat(a,2)
        ab = _mul(a,b)
        i = _unit(2)
        na,nb = sub(i,a),sub(i,b)
        self.assertEqual(det(na),1)
        self.assertEqual(ab,[(-1,0),(0,-1)])
        for v in _unit(2):
            s2 = col(v,nb)
            s1 = tuple(-x for x in col(s2,a))
            periods = tuple(x-y for x,y in zip(col(s1,nb),col(s2,na),strict=True))
            self.assertEqual(periods,tuple(-2*x for x in s2))
        periods = [tuple(-2*x for x in col(v,nb)) for v in i]
        self.assertEqual(abs(det(periods)),12)
        self.assertEqual(gram(periods,periods,G6),[[12*x for x in row] for row in G6])
        # Check the minimal period on the two-dimensional integer hexagonal
        # lattice independently of an overall radius. The analytic bound is
        # 2*(m*m+m*n+n*n) >= 2 for nonzero integral (m,n).
        self.assertEqual(min(_dot(v,_apply(v,G6)) for v in product(range(-2,3),repeat=2)
                             if any(v)),2)

    def test_fixed_zero_mode_dimensions_and_normalization_powers(self):
        a = _diag(A3,A6)
        dims = [4-_rank(sub(powmat(a,k),_unit(4))) for k in (0,1,2,3)]
        self.assertEqual(dims,[4,0,0,2])
        # Twice the radius exponent, with unnormalized two-point functions
        # scaling as R^(d_i-4), and the bare three-point as R^(-4).
        twice_cft = -2*dims[0]-sum(d-dims[0] for d in dims[1:])
        self.assertEqual(twice_cft,2)
        self.assertEqual(twice_cft-dims[0],-2)
