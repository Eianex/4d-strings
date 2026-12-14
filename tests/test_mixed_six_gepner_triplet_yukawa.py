"""The marked singlet Yukawa with a connected natural triplet cover."""
import unittest
from collections import Counter
from fractions import Fraction as F
from itertools import product

from sympy import I, residue, series, simplify, sqrt, symbols

from test_mixed_six_gepner_nine import GROUP, A, B, E, R, Z, centered, cl, cycles, inv, mul
from test_mixed_six_gepner_vertices import cover_weight
from test_mixed_six_monomial_cubic import lifts, projection_dims

LENGTHS={
    R:((6,),(2,1)),
    B:((3,1,1,1),(3,)),
    A:((2,2,2),(2,1)),
}
RIGHT={
    R:((F(5,2),),(F(1,2),0)),
    B:((1,0,0,0),(2,)),
    A:((F(3,2),F(1,2),F(1,2)),(F(1,2),0)),
}
LEFT={
    R:((F(5,2),),(F(-3,2),-1)),
    B:((-2,0,0,0),(2,)),
    A:((F(-3,2),F(1,2),F(1,2)),(F(1,2),0)),
}


def weight(g,values):
    return sum(cover_weight(l,F(m)) for ls,ms in zip(LENGTHS[g],values, strict=False)
               for l,m in zip(ls,ms, strict=False))  # noqa: E741


def lift_flow(g,eta):
    return tuple(tuple(m+eta*l for l,m in zip(ls,ms, strict=False))  # noqa: E741
                 for ls,ms in zip(LENGTHS[g],RIGHT[g], strict=False))


def ledger(act):
    out=Counter()
    for g,a in product(sorted({min(cl(g)) for g in GROUP}),range(3)):
        out.update(projection_dims(act,g,a))
    return out


class TestGepnerTripletYukawa(unittest.TestCase):
    def test_exact_puncture_weights_and_gluing(self):
        for g,osc in zip((R,B,A),(F(1,6),F(1,3),F(1,2)), strict=False):
            self.assertEqual(weight(g,RIGHT[g]),F(1,2))
            self.assertEqual(weight(g,LEFT[g])+osc,1)
            self.assertEqual(sum(sum(ms) for ms in LEFT[g]),0)
            eta=-1 if g==R else 0
            parent=lift_flow(g,F(eta))
            shifts=[(m-n)/3 for xs,ys in zip(LEFT[g],parent, strict=False)
                    for m,n in zip(xs,ys, strict=False)]
            self.assertTrue(all(k.denominator==1 for k in shifts))
            self.assertEqual((sum(shifts)+int(g!=R))%2,0)
            self.assertEqual((sum(shifts)+2*(1-weight(g,parent)))%2,0)
        right={g:lift_flow(g,F(-1,2) if g!=A else F(0)) for g in (R,B,A)}
        for block in (0,1):
            self.assertEqual(sum(sum(LEFT[g][block]) for g in (R,B,A)),0)
            self.assertEqual(sum(sum(right[g][block]) for g in (R,B,A)),0)

    def test_two_monodromy_orbits_and_center_action(self):
        act=next(lifts(1))[2]
        for g in (R,B,A):
            p,v=act[g]
            self.assertFalse(any(v))
            for idx,part in enumerate(LENGTHS[g]):
                self.assertCountEqual([len(c) for c in cycles(p) if (c[0]>=6)==idx],part)
            for block in (0,1):
                d=sum(LENGTHS[g][block])
                self.assertEqual(sum(d-len(LENGTHS[x][block]) for x in (R,B,A)),2*d-2)
        self.assertEqual(mul(mul(R,B),A),E)
        self.assertEqual(set(centered(R)),{E,R,inv(R),Z,inv(Z),mul(R,Z)})
        self.assertEqual({act[g][0][6:] for g in (E,Z,inv(Z))},{(6,7,8)})
        pc=cycles(act[A][0])
        main={frozenset(c) for c in pc if c[0]<6}
        a=min(main,key=lambda c:min(c))
        a_orbit={frozenset(act[g][0][i] for i in a) for g in (E,Z,inv(Z))}
        self.assertEqual(a_orbit,main)
        self.assertEqual(len(main),3)

    def test_cubic_cover_and_coord_normal_ordering(self):
        x,w=symbols('x w')
        f=x**2*(3-2*x)
        self.assertEqual(f.expand(),(-2*x**2*(x-F(3,2))).expand())
        self.assertEqual((f-1).expand(),(-(x-1)**2*(2*x+1)).expand())
        # B at infinity, s-1 = 1/(f-1) has order 3.
        self.assertEqual(series(1/(f.subs(x,1/w)-1),w,0,4).removeO(),-w**3/2)
        # A at x=1. The root is chosen locally; its sign is inessential.
        z=I*sqrt(3)*w*(1+w/3)
        exact_square=simplify((f.subs(x,1+w)-1)/f.subs(x,1+w))
        self.assertEqual(series(exact_square-z**2,w,0,4).removeO(),0)
        j=1/(2*sqrt(3)*w)-3/(2*sqrt(3)*(1+w))-1/(sqrt(3)*(w-F(1,2)))
        flat=residue(j/(I*sqrt(3)*w),w,0)
        correct=residue(j/z,w,0)
        self.assertEqual(simplify(flat),-I/6)
        self.assertEqual(simplify(correct),-I/9)
        self.assertNotEqual(correct,0)
        self.assertEqual(simplify(correct/3),-I/27)  # includes the main cover

    def test_relative_gauge_charge_and_three_field_flatness_filter(self):
        # J_M - 2 J_T is orthogonal to the total N=2 current.
        k_main,k_triplet=2,1
        self.assertEqual(k_main-2*k_triplet,0)
        self.assertEqual(k_main+4*k_triplet,6)
        charges=[F(sum(LEFT[g][0])-2*sum(LEFT[g][1]),3) for g in (R,B,A)]
        self.assertEqual(charges,[F(5,2),-2,F(-1,2)])
        self.assertEqual(sum(charges),0)
        # The only gauge-invariant cubic has one of each leg.
        zeros=[powers for powers in product(range(4),repeat=3)
               if sum(powers)==3 and sum(p*q for p,q in zip(powers,charges, strict=False))==0]
        self.assertEqual(zeros,[(1,1,1)])
        # Its quadratic F-terms kill any support of size at least 2,
        # whereas every nonempty one-field axis has a signed D-term.
        for support in product((False,True),repeat=3):
            f_flat=sum(support)<2
            active=[q for flag,q in zip(support,charges, strict=False) if flag]
            d_flat_possible=not active or min(active)<0<max(active)
            self.assertEqual(f_flat and d_flat_possible,not any(support))

    def test_distinct_number_of_protected_states(self):
        first,second=[ledger(next(lifts(i))[2]) for i in (0,1)]
        self.assertEqual((first[1,1],second[1,1]),(49,25))
        self.assertEqual((first[2,1],second[2,1]),(1,1))
        self.assertEqual((sum(first.values()),sum(second.values())),(104,56))


if __name__=="__main__":
    unittest.main()
