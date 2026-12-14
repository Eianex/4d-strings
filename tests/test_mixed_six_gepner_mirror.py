"""Finite charge and projective action checks for the Hesse mirror candidate."""

import unittest
from collections import Counter
from fractions import Fraction as F
from itertools import product

A = (3,4,5,0,1,2,7,6,8)
AC = ((0,3),(1,4),(2,5),(6,7),(8,))
J = (1,)*9
D1 = (0,1,2)+(0,)*6
D2 = (0,)*3+(0,1,2)+(0,)*3
SIZES = (0,3,6)


def moddot(u,v):
    return sum(a*b for a,b in zip(u,v, strict=False))%3


def act(v):
    return tuple(v[i] for i in A)


def small():
    return {tuple((a*j+b*k+c*l)%3 for j,k,l in zip(D1,D2,J, strict=False))  # noqa: E741
            for a,b,c in product(range(3),repeat=3)}


def phase_groups():
    h=small()
    hd={v for v in product(range(3),repeat=9) if all(moddot(v,x)==0 for x in (J,D1,D2))}
    return h,hd


def monomials(fixed):
    for bits in product(range(2),repeat=len(fixed)):
        w=[0]*9
        for i,b in zip(fixed,bits, strict=False):
            w[i]=1+b
        yield sum(bits),tuple(w)


def ledger(group,annihilator,twisted):
    plus={v for v in group if act(v)==v}
    rows=Counter()
    for v in (plus if twisted else group):
        if not twisted and v>act(v):
            continue
        cs=AC if twisted else tuple((i,) for i in range(9))
        frac=[(F(v[c[0]],3)+F(j,len(c)))%1 for c in cs for j in range(len(c))]
        d=sum(t!=0 for t in frac)
        fixed=[c[0] for c in cs if v[c[0]]==0]
        for m,w in monomials(fixed):
            if twisted:
                if any(moddot(w,h) for h in plus):
                    continue
            else:
                if w not in annihilator:
                    continue
                if v==act(v):
                    if w>act(w):
                        continue
                    swaps=sum(i<A[i] for i in fixed if A[i] in fixed)
                    if w==act(w) and swaps%2:
                        continue
            rows[sum(frac)+F(m-d,3),sum((-t)%1 for t in frac)+F(m-d,3)]+=1
    return rows


def project(v):
    return tuple((v[k+i]-v[k+2])%3 for k in SIZES for i in range(2))


def geom(v):
    return tuple(sum(v[k:k+3])%3 for k in SIZES)


class TestMirrorCandidate(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.h,cls.hd=phase_groups()

    def test_projective_translation_kernel_and_section(self):
        h,hd=self.h,self.hd
        self.assertEqual((len(h),len(hd)),(27,729))
        self.assertEqual((len({v for v in h if act(v)==v}),
                          len({v for v in hd if act(v)==v})),(9,27))
        self.assertTrue(all(act(v) in hd for v in hd))
        self.assertEqual(len({project(v) for v in hd}),27)
        self.assertEqual({geom(v) for v in hd},
                         {(i,j,(-i-j)%3) for i,j in product(range(3),repeat=2)})
        self.assertEqual({project(v) for v in hd if geom(v)==(0,0,0)},
                         {(0,0,0,0,0,0),(0,0,0,0,1,2),(0,0,0,0,2,1)})
        for i,j in product(range(3),repeat=2):
            v=(i,0,0,j,0,0,0,0,(-i-j)%3)
            self.assertIn(v,hd)
            self.assertEqual(geom(v),(i,j,(-i-j)%3))
            self.assertEqual(act(v),(j,0,0,i,0,0,0,0,(-i-j)%3))

    def test_mirror_every_permutation_level(self):
        h,hd=self.h,self.hd
        expected0={(0,0):1,(0,3):1,(3,0):1,(3,3):1,(1,1):44,(2,2):44}
        expected1={(1,1):5,(2,2):5,(2,1):1,(1,2):1}
        for a,b in enumerate((expected0,expected1)):
            original=ledger(h,hd,bool(a))
            dual=ledger(hd,h,bool(a))
            self.assertEqual(original,b)
            self.assertEqual(dual,{(3-p,q):n for (p,q),n in b.items()})

    def test_fourier_twisted_holonomy_normalization(self):
        # If either A holonomy is nontrivial, the negative component
        # of every flat pair can be removed by a common phase conjugation.
        for group in (self.h,self.hd):
            vplus={v for v in group if act(v)==v}
            for a,b in ((1,0),(0,1),(1,1)):
                counts=Counter()
                for u,v in product(group,repeat=2):
                    au=act(u) if b else u
                    av=act(v) if a else v
                    if not all((i+j-k-l)%3==0 for i,j,k,l in zip(u,av,v,au, strict=False)):  # noqa: E741
                        continue
                    norm=lambda x:tuple(2*(i+j)%3 for i,j in zip(x,act(x), strict=False))  # noqa: E731
                    counts[norm(u),norm(v)]+=1
                self.assertEqual(set(counts),set(product(vplus,repeat=2)))
                self.assertEqual(set(counts.values()),{len(group)//len(vplus)})
