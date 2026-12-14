"""Charge certificates for the A24 perturbative FI branch."""
import unittest
from collections import Counter
from functools import cache
from itertools import product

from sympy import Matrix

from test_mixed_six_a24_projected_index import projected_twisted, projected_untwisted

ELL=(0,0,0,1,-1,2,0,-2,0,0)
X=(6,6,-24,16,-4,26,6,-14,-24,-30)
Y=(-6,-6,24,4,-16,14,-6,-26,24,30)


def charge(p):
    """Fixed Cartan charges in units 1/60 before the Higgsing."""
    return sum(p[:6]),sum(p[6:12]),*p[12:19],p[23]-p[24]


def neg(p):
    return tuple(-a for a in p)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b, strict=False))


def residual(q):
    """Integral coordinates modulo span(X,Y)=span(X,ELL)."""
    z=tuple(6*a-q[0]*b for a,b in zip(q,X, strict=False))
    return tuple(a-z[3]*b for a,b in zip(z,ELL, strict=False))


@cache
def spectrum():
    d=projected_twisted()
    d[0]=projected_untwisted()
    for k in (1,2):
        d[6-k]={neg(p):(s,n) for p,(n,s) in d[k].items()}
    sectors={k:tuple(Counter() for _ in range(2)) for k in range(6)}
    for k,states in d.items():
        for p,(neg_h,pos_h) in states.items():
            for i,n in enumerate((neg_h,pos_h)):
                if n:
                    sectors[k][i][charge(p)]+=n
    return sectors


class TestA24FIBranch(unittest.TestCase):
    def test_exact_two_singlet_d_certificate(self):
        ds=spectrum()
        prim=ds[1][0]
        self.assertEqual((prim[X],prim[Y]),(2,2))
        self.assertFalse(ds[1][1])
        self.assertEqual(sum(prim.values()),64)
        # No weight of absolute Cartan charge 2: (0,0) weights in this
        # sector cannot be components of a higher integral-spin irrep.
        self.assertEqual({(q[0]-q[1],q[2]-q[8]) for q in prim},
                         {(-60,0),(0,0),(60,0)})
        for q in (X,Y):
            self.assertEqual((q[0]-q[1],q[2]-q[8]),(0,0))
            self.assertEqual(dot(ELL,q),100)
        self.assertEqual(tuple(a+b for a,b in zip(X,Y, strict=False)),tuple(20*a for a in ELL))
        self.assertEqual(Matrix([X,Y]).rank(),2)
        d=Counter()
        for sector in ds.values():
            d.update(sector[0])
        self.assertEqual(tuple(sum(q[i]*n for q,n in d.items()) for i in range(10)),
                         tuple(-480*a for a in ELL))

    def test_no_single_off_support_perturbative_f_source(self):
        ds=spectrum()
        allowed=set().union(*(set(d[0]) for d in ds.values()))
        # On the original mass shell, |dot(q,ELL)| <= 60 sqrt(2*10).
        # Three or more supported factors each carry +100 and cannot match.
        self.assertEqual(dot(ELL,ELL),10)
        self.assertLess(60**2*2*dot(ELL,ELL),300**2)
        self.assertTrue(all(dot(q,ELL)**2<=60**2*2*dot(ELL,ELL) for q in allowed))
        for n,m in product(range(3),repeat=2):
            if 1<=n+m<=2:
                target=tuple(-(n*a+m*b) for a,b in zip(X,Y, strict=False))
                self.assertNotIn(target,allowed)

    def test_conservative_chirality_after_both_broken_directions(self):
        ds=spectrum()
        self.assertEqual(residual(X),(0,)*10)
        self.assertEqual(residual(Y),(0,)*10)
        self.assertEqual(Matrix.hstack(*(Matrix(residual(x)) for x in Matrix.eye(10).tolist())).rank(),8)  # noqa: E501
        n,s=Counter(),Counter()
        for q,num in ds[1][0].items():
            n[residual(q)]+=num
        for sector in ds.values():
            for q,num in sector[1].items():
                s[residual(q)]+=num
        self.assertEqual(Counter((a,s[q]) for q,a in n.items()),
                         {(2,0):16,(2,1):4,(2,2):10,(4,45):1})
        self.assertEqual(sum(max(0,a-s[q]) for q,a in n.items()),36)
        self.assertEqual(n[(0,)*10]>0,True)
        self.assertGreaterEqual(s[(0,)*10], n[(0,)*10])


if __name__=="__main__":
    unittest.main()
