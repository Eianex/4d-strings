"""Marked radius ray: exact mode and common affine covering checks."""
import unittest
from fractions import Fraction as F
from itertools import product

from test_mixed_six_gepner_hesse_yukawa import allowed, rows
from test_mixed_six_gepner_triplet_affine_phase import K, group, parts

IDENTITY = (0,0,0,0,0)


def weights(lengths, momenta):
    return sum(m*m/(6*n)+(n-1/n)/24
               for n,m in zip(map(F,lengths),map(F,momenta), strict=False))


def inv(g):
    return next(h for h in K if group(g,h)==IDENTITY)


def order(g):
    x=g
    for i in range(1,7):
        if x==IDENTITY:
            return i
        x=group(g,x)
    raise AssertionError(g)


def generated(*gs):
    h={IDENTITY}
    while (j:=h|{group(g,x) for g,x in product(gs,h)})!=h:
        h=j
    return h


class TestTripletLargeArea(unittest.TestCase):
    def test_partial_modes_from_original_covers(self):
        data = (
            (((6,),(2,1)),((F(5,2),),(-F(3,2),-1)),((F(5,2),),(F(1,2),0)),
             (F(1,6),0)),
            (((3,1,1,1),(3,)),((-2,0,0,0),(2,)),((1,0,0,0),(2,)),(F(1,3),0)),
            (((2,2,2),(2,1)),((-F(3,2),F(1,2),F(1,2)),(F(1,2),0)),
             ((F(3,2),F(1,2),F(1,2)),(F(1,2),0)),(0,F(1,2))),
        )
        for (lengths, ml, mr, excit), (_, pair, third, left, right) in zip(data,rows, strict=False):
            for l,m,y,ex,ol,orr,ang in zip(lengths,ml,mr,excit,left,right,(pair,(third,)), strict=False):  # noqa: E501, E741
                self.assertEqual((weights(l,m)+ex,sum(m)*F(1,3)),ol)
                self.assertEqual((weights(l,y),-sum(y)*F(1,3)),orr)
                self.assertEqual(list(allowed(ang,*orr,sign=-1)),
                                 [(tuple(-a for a in ang),0)])
                self.assertEqual(len(list(allowed(ang,*ol,idle_vacuum=True))),1)
        self.assertEqual([list(allowed(angs,*lr,idle_vacuum=True))[0][1]
                          for _,a,b,l,_ in rows for angs,lr in zip((a,(b,)),l, strict=False)],  # noqa: E741
                         [F(1,6),0,F(1,3),0,F(1,6),F(1,2)])

    def test_compatible_triples_and_common_affine_cover(self):
        # q represented using geometric generator ω, not W inverse.
        b,a=(2,0,1,0,0),(0,0,2,2,1)
        r=inv(group(b,a))
        self.assertEqual([order(g) for g in (r,b,a)],[6,3,6])
        cls=lambda x:{group(group(g,x),inv(g)) for g in K}  # noqa: E731
        cb,ca=cls(b),cls(a)
        self.assertEqual((len(cb),len(ca)),(2,9))
        # One orbit on ordered compatible (B,A), thus one cover type.
        self.assertEqual({(group(group(g,b),inv(g)),group(group(g,a),inv(g)))
                          for g in K},set(product(cb,ca)))
        self.assertEqual({inv(group(i,j)) for i,j in product(cb,ca)},cls(r))
        mon=generated(a,b)
        self.assertEqual(len(mon),54)
        self.assertEqual(len({parts(g)[2] for g in mon}),18)
        self.assertEqual(len({parts(g)[0] for g in mon if not g[4]}),9)
        self.assertEqual(len([g for g in mon if parts(g)[2]==(0,0,0)]),3)
        self.assertEqual(len([g for g in mon if not g[4] and parts(g)[0]==(0,0,0)]),3)
        self.assertEqual(1+F(54,2)*(1-F(1,6)-F(1,3)-F(1,6)),10)
        self.assertEqual(parts(b)[1],(0,0,0))


if __name__=="__main__":
    unittest.main()
