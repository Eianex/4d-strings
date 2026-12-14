"""Marked dual Yukawa: exact level, orientation and representative checks."""
import unittest
from fractions import Fraction as F
from itertools import product

from sympy import Matrix, simplify, symbols

from test_mixed_six_gepner_fixed_waves import fourier_coeffs
from test_mixed_six_gepner_geometric_theta import moment, shell

rows = (
    # name, pair angles, third angle, left pair and third, right pair and third
    ("R", (F(2, 3), F(1, 6)), F(1, 6),
     ((F(7, 12), F(5, 6)), (F(5, 12), F(-5, 6))),
     ((F(5, 12), F(-5, 6)), (F(1, 12), F(-1, 6)))),
    ("B", (F(1, 3), F(0)), F(2, 3),
     ((F(2, 3), F(-2, 3)), (F(1, 3), F(2, 3))),
     ((F(1, 6), F(-1, 3)), (F(1, 3), F(-2, 3)))),
    ("A", (F(2, 3), F(1, 6)), F(1, 6),
     ((F(5, 12), F(-1, 6)), (F(7, 12), F(1, 6))),
     ((F(5, 12), F(-5, 6)), (F(1, 12), F(-1, 6)))),
)


def allowed(angles, h, q, sign=1, idle_vacuum=False):
    floor = sum(a*(1-a)/2 for a in angles)
    # |f| <= sqrt(2h) < 2; integer offsets outside this box exceed h.
    for offsets in product(range(-2, 3), repeat=len(angles)):
        fs = tuple(sign*a+n for a, n in zip(angles, offsets, strict=False))
        if idle_vacuum and any(f for a, f in zip(angles, fs, strict=False) if not a):
            continue
        e = h-floor-sum(f*f/2 for f in fs)
        if sum(fs) == q and e >= 0:
            yield fs, e


def weight(x, exchanged):
    return sum((F(v*v, 48) + F(1, 16)) if exchange else F(v*v, 24)
               for v, exchange in zip(x, exchanged, strict=False))


def charge(x):
    return sum(x, 0)*F(1, 6)


def mul(a,b):
    # a[3] swaps the two torus entries of b, and negates the third torus
    # geometrically (it commutes with the phase on that torus).
    ib = (1,0,2) if a[3] else (0,1,2)
    return tuple((a[i]+b[ib[i]])%3 for i in range(3)) + (a[3]^b[3],)


class TestDualYukawa(unittest.TestCase):
    def test_partial_weights_from_fermat_cover(self):
        for i, (x, y) in enumerate((
            ((3,-1,3,-3,-2),(1,1,3,1,0)),
            ((0,0,-4,0,0,0,2,0,2),(0,2,0,0,0,0,2,0,2)),
            ((-3,1,1,1,0),(3,1,1,1,0)),
        )):
            _, _, _, left, right = rows[i]
            p = 6 if i == 1 else 3
            lengths = (False,)*9 if i == 1 else (True,)*4+(False,)
            for vals, specs, excitation in ((x,left,F(1,2) if i==2 else 0),(y,right,0)):
                self.assertEqual((weight(vals[:p],lengths[:p]), charge(vals[:p])), specs[0] if specs is left else (specs[0][0],-specs[0][1]))  # noqa: E501
                self.assertEqual((weight(vals[p:],lengths[p:])+excitation, charge(vals[p:])), specs[1] if specs is left else (specs[1][0],-specs[1][1]))  # noqa: E501

    def test_unique_left_levels_no_bosonic_right_oscillators(self):
        for (_, ang, a3, left, right), residuals, charges in zip(
            rows, ((F(1,6),0),(F(1,3),0),(F(1,6),F(1,2))),
            (((F(2,3),F(1,6)),(-F(5,6),)),
             ((-F(2,3),0),(F(2,3),)),
             ((-F(1,3),F(1,6)),(F(1,6),))), strict=False,
        ):
            for alpha, l, r, residual, f in zip((ang,(a3,)),left,right,residuals,charges, strict=False):  # noqa: E501, E741
                self.assertEqual(list(allowed(alpha,*l,idle_vacuum=True)),[(f,residual)])
                self.assertEqual(list(allowed(alpha,*r,sign=-1)),
                                 [(tuple(-a for a in alpha),0)])
        self.assertIn(((F(1,3),-1),0),list(allowed((F(1,3),0),F(2,3),-F(2,3))))
        self.assertEqual(2*F(1,6),F(1,3))  # pair cover
        self.assertEqual(3*F(1,6),F(1,2))  # third torus
        self.assertGreater(1-F(1,6),F(1,2))

    def test_nonabelian_triples_make_one_orbit(self):
        group = [(*q,a) for q in product(range(3),repeat=3)
                 for a in range(2) if sum(q)%3==0]
        idn = (0,0,0,0)
        inv = {g:next(h for h in group if mul(g,h)==idn) for g in group}
        def conj(g,h):
            return mul(mul(g,h),inv[g])
        r,b,a = (1,0,2,1),(1,0,2,0),(2,2,2,1)
        self.assertEqual(mul(r,mul(b,a)),idn)
        cls_b = {conj(g,b) for g in group}
        cls_a = {conj(g,a) for g in group}
        self.assertEqual((len(cls_b),len(cls_a)),(2,3))
        orbit = {(conj(g,b),conj(g,a)) for g in group}
        self.assertEqual(orbit,set(product(cls_b,cls_a)))
        self.assertEqual(len([g for g in group if (conj(g,b),conj(g,a))==(b,a)]),3)

    def test_odd_fourier_and_slope(self):
        for d in range(3):
            coeff = fourier_coeffs(tuple((x+d)%3 for x in (1,2,0)))
            self.assertNotEqual(coeff[1],coeff[2])
        for n in range(1,16):
            if shell(0,n):
                self.assertEqual(moment(shell(0,n),3,0),(0,0))
            if shell(1,n):
                self.assertEqual(moment(shell(1,n),3,0),
                                 tuple(-x for x in moment(shell(2,n),3,0)))
        self.assertEqual(moment(shell(1,1),3,0),(3,0))
        self.assertEqual(moment(shell(1,4),3,0),(-24,0))

    def test_elliptic_lift_keeps_translation_and_rotation(self):
        lift = Matrix([[-1,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,-1]])
        rotation = Matrix([[0,0,0,1],[0,0,-1,0],[0,1,-1,0],[-1,0,0,-1]])
        self.assertEqual(lift**3,Matrix.eye(4))
        self.assertEqual(lift*rotation,rotation*lift)
        centre = Matrix([[-1,1,1,1]])
        self.assertEqual((centre*lift-centre).applyfunc(lambda n:n%3),Matrix.zeros(1,4))
        tau,m1,m2,n1,n2 = symbols("tau m1 m2 n1 n2")
        a,b,c,d = lift*Matrix([m1,m2,n1,n2])
        t = -1/(tau+1)
        self.assertEqual(simplify((tau+1)*(b-t*a)+m2-tau*m1),0)
        self.assertEqual(simplify((tau+1)*(c+t*d)+n1+tau*n2),0)


if __name__ == "__main__":
    unittest.main()
