"""Exact monomial charge filter and labelled phase-lift classification."""

import unittest
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product

from test_mixed_six_gepner_nine import GROUP, A, B, R, T, Z, cycles, inv, mul
from test_mixed_six_permutation_dimension import generated


def c(k):
    return F(3*k,k+2)


def floor_right(ell,k,s):
    w=F(1,k+2)
    if not s:
        return (ell-1)*(F(1,2)-w)
    return F(ell-1,2)+1-s-ell*w


def right_spectrum(blocks):
    q=sum(floor_right(*block) for block in blocks)
    fixed=[k for ell,k,s in blocks if not s]
    return {q+sum(F(m,k+2) for m,k in zip(ms,fixed, strict=False))
            for ms in product(*(range(k+1) for k in fixed))}


def spectator_actions(levels):
    n=len(levels)
    for p in permutations(range(n)):
        if any(levels[i]!=levels[j] for i,j in enumerate(p)):
            continue
        cs=cycles(p)
        if any(6%len(cyc) for cyc in cs):
            continue
        for ns in product(*(range(k+2) for k in levels)):
            xs=tuple(F(m,k+2) for m,k in zip(ns,levels, strict=False))
            det=(sum(xs)+F(n-len(cs),2)+F(1,2))%1  # includes the six-cycle
            if det:
                continue
            blocks=[(len(cyc),levels[cyc[0]],sum(xs[i] for i in cyc)%1) for cyc in cs]
            if any(F(6,ell)*s%1 for ell,k,s in blocks):
                continue
            yield blocks


def characters(h):
    rows={}
    reps=sorted(h)
    for a,b in product(range(3),repeat=2):
        f={g:(a*g[0]+b*g[2])%3 for g in reps}
        if all(f[mul(g,k)]==(f[g]+f[k])%3 for g,k in product(reps,repeat=2)):
            rows[tuple(f[g] for g in reps)]=f
    return tuple(rows.values())


def coset_lift(h,char):
    def representative(g):
        return min(mul(g,t) for t in h)
    reps=sorted({representative(g) for g in GROUP})
    index={x:i for i,x in enumerate(reps)}
    out={}
    for g in GROUP:
        p=[]
        v=[0]*len(reps)
        for x in reps:
            gx=mul(g,x)
            y=representative(gx)
            i=index[y]
            p.append(i)
            v[i]=char[mul(inv(y),gx)]
        out[g]=(tuple(p),tuple(v))
    return out


def concatenate(*acts):
    out={}
    for g in GROUP:
        p,v=[],[]
        for act in acts:
            pp,vv=act[g]
            p.extend(len(v)+i for i in pp)
            v.extend(vv)
        out[g]=tuple(p),tuple(v)
    return out


def sums_and_lengths(p,v):
    return sorted((len(cyc),sum(v[i] for i in cyc)%3) for cyc in cycles(p))


class TestMonomialDimension(unittest.TestCase):
    def test_age_formula_in_both_fixed_and_nonfixed_cases(self):
        for ell,k in product((1,2,3,6),range(1,8)):
            for m in range(k+2):
                s=F(m,k+2)
                args=[(s+j)/ell for j in range(ell)]
                expected=sum((-x)%1 for x in args)-F(sum(x!=0 for x in args),k+2)
                self.assertEqual(floor_right(ell,k,s),expected)

    def test_central_budget_and_exact_chiral_ghost_weight(self):
        self.assertEqual(15-F(3*5,2)-6*c(1),F(3,2))
        high=tuple(spectator_actions((2,)))
        self.assertEqual(high,([(1,2,F(1,2))],))
        self.assertEqual(right_spectrum([(6,1,F(0))]+high[0]),{F(13,12),F(17,12)})
        self.assertFalse(any(spectator_actions((1,))))
        six=(6,1,F(0))
        pairs={(k,l) for k,l in product(range(1,12),repeat=2) if c(k)+c(l)==3}  # noqa: E741
        self.assertEqual(pairs,{(1,4),(2,2),(4,1)})
        result={}
        for levels in ((1,1,1),(1,4),(2,2)):
            result[levels]={tuple(sorted(x)) for x in spectator_actions(levels)
                            if F(1) in right_spectrum([six]+x)}
        self.assertEqual(result,{(1,1,1):{((1,1,F(0)),(2,1,F(0)))},(1,4):set(),(2,2):set()})

    def test_all_labelled_phase_lifts_and_basic_B_signal(self):
        diag=generated(mul(T,Z))
        horiz=generated(T)
        sign=generated(T,Z)
        natural=generated(A,Z)
        allg=frozenset(GROUP)
        for hs,expected in (
            ((diag,sign,allg),9),
            ((diag,natural),3),
            ((horiz,natural),3)):
            kept=0
            b_floors=Counter()
            for chars in product(*(characters(h) for h in hs)):
                act=concatenate(*(coset_lift(h,ch) for h,ch in zip(hs,chars, strict=False)))
                if sums_and_lengths(*act[R])!=[(1,0),(2,0),(6,0)]:
                    continue
                kept+=1
                for g,k in product(GROUP,repeat=2):
                    p,v=act[g]
                    pp,vv=act[k]
                    pk,vk=act[mul(g,k)]
                    self.assertEqual(pk,tuple(p[i] for i in pp))
                    self.assertEqual(vk,tuple((v[p[i]]+vv[i])%3 for i in
                                              sorted(range(9),key=lambda j:p[j])))
                    self.assertEqual(sum(v)%3,0)
                data=sums_and_lengths(*act[B])
                qr=sum(floor_right(ell,1,F(s,3)) for ell,s in data)
                ql=sum(floor_right(ell,1,F((-s)%3,3)) for ell,s in data)
                b_floors[ql,qr]+=1
            self.assertEqual(kept,expected)
            if hs==(diag,sign,allg):
                expected_b={(F(1,3)+d+a,F(1,3)+d+b): weight
                            for d,weight in ((F(0),1),(F(1,3),2))
                            for a,b in ((0,0),(0,1),(1,0))}
            elif hs==(diag,natural):
                expected_b={(F(2,3)+a,F(2,3)+b):1 for a,b in ((0,0),(0,1),(1,0))}
            else:
                expected_b={(F(1),F(1)):3}
            self.assertEqual(b_floors,expected_b)
