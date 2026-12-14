"""Charge and scale checks for the SQCD limit of the elliptic FI vacuum."""
import unittest
from collections import Counter

from sympy import Matrix, diff, simplify, symbols
from sympy import Rational as R

from test_mixed_six_a24_fi_representations import ANTI, FUND, normalized_weight
from test_mixed_six_a24_phi6_elliptic_discrete_fi import AX, pure
from test_mixed_six_a24_phi6_elliptic_fi import D6, SUPPORT, vsum
from test_mixed_six_a24_phi6_elliptic_light import (
    colored_mass_rows,
    matching_bound,
    residual,
    spectrum,
)


class TestA24EllipticADS(unittest.TestCase):
    def test_exact_flavor_bound_and_invariant_thresholds(self):
        edges, left, right, _ = colored_mass_rows()
        self.assertEqual((sum(left.values()), sum(right.values())), (10, 10))
        self.assertEqual((len(edges), matching_bound(edges, left, right)), (6, 5))
        for (k, q), (j, p) in edges:
            self.assertEqual(tuple(a+b for a,b in zip(residual(q),residual(p),strict=True)),(0,0))
            self.assertEqual((pure(k,q)+pure(j,p))%6,0)
        self.assertEqual(tuple(33-(10-r) for r in range(6)),(23,24,25,26,27,28))

    def test_determinant_charges_and_canonical_d_ray(self):
        out = Counter()
        rows = []
        for k, table in spectrum().items():
            for q, m in table.items():
                w = normalized_weight(q)
                if w not in FUND and w not in ANTI:
                    continue
                rows.append((k,q,m))
                out[w] += m
        self.assertEqual(out, {w: 10 for w in FUND | ANTI})
        detq=Matrix(vsum(tuple(m for _,q,m in rows),tuple(q for _,q,m in rows)))/11
        self.assertEqual(detq,AX)
        self.assertEqual(sum(R(m,11)*k for k,q,m in rows)%6,2)
        self.assertEqual(tuple(sum(R(m,11)*residual(q)[i] for k,q,m in rows)
                               for i in range(2)),(0,0))
        self.assertEqual(sum(R(m,11)*pure(k,q) for k,q,m in rows)%6,0)
        x=symbols('x', nonnegative=True)
        s=Matrix(vsum(D6,SUPPORT))
        self.assertEqual(s,-AX/4)
        self.assertEqual((s*(1+4*x)+x*detq-s).applyfunc(simplify),Matrix.zeros(18,1))

    def test_ads_radial_scaling_and_scale_matching(self):
        t,lmb,k=symbols('t Lambda K',positive=True)
        for f in range(5,11):
            a=R(2*f,11-f)
            b=33-f
            r=10-f
            self.assertEqual(b,23+r)
            self.assertEqual(R(b,11-f)-a,3)
            w=(11-f)*lmb**R(b,11-f)/t**a
            self.assertEqual(simplify(w.subs(t,k*lmb)-(11-f)*lmb**3/k**a),0)
            self.assertEqual(simplify(diff(w,t).subs(t,k*lmb)+2*f*lmb**2/k**(a+1)),0)
