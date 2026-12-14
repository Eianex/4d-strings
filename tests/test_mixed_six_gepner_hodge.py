"""Full, exact B-model charge ledger for the Gepner permutation quotient."""

import unittest
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

from test_mixed_six_gepner_nine import GROUP, A, E, T, Z, centered, cl, cycles, perm

EXPECTED = {(0,0):1, (0,3):1, (3,0):1, (3,3):1,
            (1,1):49, (2,2):49, (1,2):1, (2,1):1}


def fixed(g,a):
    return [c for c in cycles(perm(g)) if a*len(c)%3==0]


def fixed_action(g,a,h,b):
    basis=fixed(g,a)
    lookup={i:(k,s) for k,c in enumerate(basis) for s,i in enumerate(c)}
    ph=perm(h)
    data=[lookup[ph[c[0]]] for c in basis]
    p=tuple(k for k,_ in data)
    phase=tuple((b-a*s)%3 for _,s in data)
    # All ambient elements have determinant 1. Inverse normal determinant
    # equals fixed determinant, including the sign of its permutation.
    sign=(-1)**(len(p)-len(cycles(p)))
    return p,phase,sign


def charges(g,a,m):
    args=[(F(a,3)+F(j,len(c)))%1 for c in cycles(perm(g)) for j in range(len(c))]
    d=sum(s!=0 for s in args)
    shift=F(m-d,3)
    return sum(args)+shift, sum((-s)%1 for s in args)+shift


def projected(g,a,centralizer,m):
    n=len(fixed(g,a))
    # Character projector in Z[omega] = Z[t]/(t^2+t+1).
    coeff=[0,0,0]
    for h,b in product(centralizer,range(3)):
        p,phase,sign=fixed_action(g,a,h,b)
        for xs in combinations(range(n),m):
            if tuple(sorted(p[x] for x in xs))==xs:
                k=(sum(phase)+sum(phase[x] for x in xs))%3
                coeff[k]+=sign
    assert coeff[1]==coeff[2]
    dim=F(coeff[0]-coeff[2],3*len(centralizer))
    assert dim.denominator==1 and dim>=0
    return int(dim)


def by_orbit(g,a,centralizer,m):
    n=len(fixed(g,a))
    pending=set(combinations(range(n),m))
    operators=[fixed_action(g,a,h,b) for h,b in product(centralizer,range(3))]
    total=0
    while pending:
        xs=min(pending)
        orbit=set()
        inv=True
        for p,phase,sign in operators:
            ys=tuple(sorted(p[x] for x in xs))
            orbit.add(ys)
            if ys==xs:
                inv &= (sign==1 and (sum(phase)+sum(phase[x] for x in xs))%3==0)
        pending.difference_update(orbit)
        total+=int(inv)
    return total


def ledger(reps, only_j=False):
    out={}
    for g,a in product(reps,range(3)):
        cent=(E,) if only_j else centered(g)
        row=Counter()
        for m in range(len(fixed(g,a))+1):
            dim=projected(g,a,cent,m)
            if dim:
                row[charges(g,a,m)]+=dim
        if row:
            out[g,a]=row
    return out


class TestMixedSixGepnerHodge(unittest.TestCase):
    def test_complete_table_and_every_stabilizer(self):
        reps=tuple(sorted({min(cl(g)) for g in GROUP}))
        self.assertEqual(len(reps),9)
        for g,a in product(reps,range(3)):
            cent=centered(g)
            for m in range(len(fixed(g,a))+1):
                self.assertEqual(projected(g,a,cent,m),by_orbit(g,a,cent,m))
        rows=ledger(reps)
        toto=sum(rows.values(),Counter())
        self.assertEqual(toto,EXPECTED)
        self.assertEqual(sum(toto.values()),104)

    def test_pure_permutation_charge_one_breakdown(self):
        reps=tuple(sorted({min(cl(g)) for g in GROUP}))
        rows=ledger(reps)
        expected=(11,3,3,3,1,1,5,11,11)
        self.assertEqual(tuple(rows[g,0][1,1] for g in reps),expected)
        self.assertEqual(sum(expected),49)

    def test_marked_source_of_kahler_type_and_original_control(self):
        reps=tuple(sorted({min(cl(g)) for g in GROUP}))
        rows=ledger(reps)
        self.assertEqual([ga for ga,row in rows.items() if row[2,1]],[(A,1)])
        self.assertEqual([ga for ga,row in rows.items() if row[1,2]],[(A,2)])
        for g in (T,Z):
            h=Z if g==T else T
            for a in (1,2):
                p,ph,sign=fixed_action(g,a,h,0)
                self.assertEqual((p,set(ph),sign),((0,1),{1,2},1))
        base=sum(ledger((E,),only_j=True).values(),Counter())
        self.assertEqual(base,{(0,0):1,(1,1):84,(2,2):84,(3,3):1,(0,3):1,(3,0):1})

    def test_centralizer_action_is_representation_on_each_fixed_space(self):
        from test_mixed_six_gepner_nine import mul
        for g,a in product(GROUP,range(3)):
            cent=centered(g)
            for h,k,b,c in product(cent,cent,range(3),range(3)):
                p,q,s=fixed_action(g,a,h,b)
                p2,q2,s2=fixed_action(g,a,k,c)
                p3,q3,s3=fixed_action(g,a,mul(h,k),(b+c)%3)
                self.assertEqual(p3,tuple(p[i] for i in p2))
                self.assertEqual(q3,tuple((q[i]+j)%3 for i,j in zip(p2,q2, strict=False)))
                self.assertEqual(s3,s*s2)
