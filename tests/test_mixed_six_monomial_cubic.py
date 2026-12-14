"""Eisenstein projectors and local socle pairings of the marked cubic."""
import unittest
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product

from sympy import I, Matrix, expand, sqrt

from test_mixed_six_gepner_nine import GROUP, A, B, E, R, T, Z, centered, cl, comp, cycles, inv, mul
from test_mixed_six_monomial_dimension import characters, concatenate, coset_lift, floor_right
from test_mixed_six_permutation_dimension import (
    action_on_cosets,
    generated,
    shape,
    subgroup_reps,
    union,
)

ROOTS = (1, (-1+I*sqrt(3))/2, (-1-I*sqrt(3))/2)
ROWS = (
    (generated(mul(T,Z)), generated(T,Z), frozenset(GROUP)),
    (generated(mul(T,Z)), generated(A,Z)),
    (generated(T), generated(A,Z)),
    (generated(T), generated(T,Z), frozenset(GROUP)),
)


def lifts(row):
    for chars in product(*(characters(h) for h in ROWS[row])):
        act=concatenate(*(coset_lift(h,char) for h,char in zip(ROWS[row],chars, strict=False)))
        rs=act[R]
        if sorted((len(c),sum(rs[1][x] for x in c)%3) for c in cycles(rs[0])) != [(1,0),(2,0),(6,0)]:  # noqa: E501
            continue
        lam=chars[0][mul(T,Z) if row<2 else T]
        sig=chars[1][T] if row in (0,3) else 0
        if len(set(act.values()))==18:
            yield lam,sig,act


def fixed_lines(p,v):
    out=[]
    for c in cycles(p):
        if sum(v[i] for i in c)%3==0:
            line={c[0]:0}
            for i,j in zip(c,c[1:], strict=False):
                line[j]=(line[i]+v[j])%3
            out.append(line)
    return out


def sector(act,g,a):
    p,v=act[g]
    v=tuple((a+x)%3 for x in v)
    cs=cycles(p)
    times=[(len(c),sum(v[i] for i in c)%3) for c in cs]
    left=sum(floor_right(n,1,F((-s)%3,3)) for n,s in times)
    right=sum(floor_right(n,1,F(s,3)) for n,s in times)
    lines=fixed_lines(p,v)
    lookup={i:(k,gamma) for k,line in enumerate(lines) for i,gamma in line.items()}
    center=[]
    for h,b in product(centered(g),range(3)):
        hp,hv=act[h]
        hits=[hp[next(iter(line))] for line in lines]
        image=tuple(lookup[i][0] for i in hits)
        exp=tuple((b+hv[i]-lookup[i][1])%3 for i in hits)
        sign=(-1)**(len(image)-len(cycles(image)))
        center.append((image,exp,sign))
    return (left,right),lines,center


def projection_dims(act,g,a):
    (left,right),lines,center=sector(act,g,a)
    n=len(lines)
    out={}
    for m in range(n+1):
        trace=[0,0,0]
        for image,exp,sgn in center:
            for xs in combinations(range(n),m):
                if tuple(sorted(image[x] for x in xs))==xs:
                    trace[(sum(exp)+sum(exp[x] for x in xs))%3]+=sgn
        dim,rem=divmod(trace[0]-trace[2],len(center))
        assert trace[1]==trace[2] and not rem and dim>=0
        if dim:
            out[left+F(m,3),right+F(m,3)]=dim
    return out


def projected(act,g):
    (left,right),lines,center=sector(act,g,0)
    degree=3*(1-left)
    if left!=right or degree.denominator!=1 or not 0<=degree<=len(lines):
        return
    for m in combinations(range(len(lines)),int(degree)):
        terms={}
        for image,exp,sgn in center:
            target=tuple(next(iter(lines[i])) for i in sorted(image[j] for j in m))
            # On polynomials *and* the normal generator, transport is the
            # inverse of the two eigenvalues on the corresponding vectors.
            phase=(-sum(exp)-sum(exp[j] for j in m))%3
            terms[target]=terms.get(target,0)+sgn*ROOTS[phase]
        yield {t:c for t,x in terms.items() if (c:=expand(x))!=0}


def restrict(poly,lines):
    lookup={i:(k,gamma) for k,line in enumerate(lines) for i,gamma in line.items()}
    out={}
    for xs,c in poly.items():
        if not all(i in lookup for i in xs):
            continue
        tags=tuple(sorted(lookup[i][0] for i in xs))
        if len(set(tags))!=len(tags):
            continue
        out[tags]=out.get(tags,0)+c*ROOTS[sum(lookup[i][1] for i in xs)%3]
    return {t:c for t,x in out.items() if (c:=expand(x))!=0}


def socle(*factors):
    out=0
    for terms in product(*(f.items() for f in factors)):
        all_indices=tuple(sorted(i for xs,c in terms for i in xs))
        if all_indices==(0,1,2):
            c=1
            for _,x in terms:
                c*=x
            out+=c
    return expand(out)


def block_fix(p,v,block):
    return sum(set(c)<=block for c in fixed_lines(p,v))


def swap_component(act,g,i,j):
    p,v=act[g]
    assert p[i]==j and p[j]==i
    return transposition_local(i,j),tuple(v[x] if x in (i,j) else 0 for x in range(9))


def transposition_local(i,j):
    p=list(range(9))
    p[i],p[j]=j,i
    return tuple(p)


def monomial_product(g,h):
    p,v=g
    q,w=h
    qs=tuple(w[i] for i in sorted(range(9),key=p.__getitem__))
    return comp(p,q),tuple((a+b)%3 for a,b in zip(v,qs, strict=False))


def cup_factors(row,lam,sig,act):
    """Polynomial factors from inverse-transposition squares, up to scale."""
    pa,va=act[A]
    id0=act[E]
    if row in (0,3):
        out=[{(6,):1,(7,):1}] if sig else []
    main=set(range(6))
    residual=next(c for c in cycles(pa) if len(c)==2 and c[0]>=6)
    i,j=residual
    rp,rv=monomial_product(act[B],swap_component(act,A,i,j))
    # The residual A times BA identity used in the proof is a pair of
    # transpositions sharing a site; all residual phases are zero.
    assert sorted(len(c) for c in cycles(rp) if c[0]>=6)==[1,2]
    if row in (1,2):
        assert not any(rv[x] for x in range(6,9))
    if row in (1,2):
        out=[{(i,):1,(j,):1}]
    if row in (0,1):
        return out
    moves=[c for c in cycles(pa) if len(c)==2 and c[0]<6]
    g=act[B]
    den=[]
    for i,j in moves:
        s=swap_component(act,A,i,j)
        assert monomial_product(s,s)==id0 and not any(s[1])
        g=monomial_product(g,s)
        den.append(block_fix(*g,main))
    assert den==[1,0 if lam else 2,1],(lam,den)
    i,j=moves[-1 if lam else 1]
    return out+[{(i,):1,(j,):1}]


class TestMixedSixMonomialCubic(unittest.TestCase):
    def test_exact_marks_and_rank(self):
        for row in range(4):
            for lam,sig,act in lifts(row):
                with self.subTest(row=row,lam=lam,sig=sig):
                    dims=tuple(projection_dims(act,g,0).get((1,1),0) for g in (R,B,A))
                    b=0 if row<2 and lam else (11 if row==sig==0 else (3 if row<2 else 1))
                    if row==3:
                        b=1 if sig else 3
                    self.assertEqual(dims,(1,b,3))
                    if not b:
                        continue
                    ba=mul(B,A)
                    lines=fixed_lines(*act[ba])
                    factors=[restrict(f,lines) for f in cup_factors(row,lam,sig,act)]
                    ra=[restrict(f,lines) for f in projected(act,A)]
                    rb=[restrict(f,lines) for f in projected(act,B)]
                    rank=Matrix([[socle(x,y,*factors) for y in rb] for x in ra]).rank()
                    expected=3 if row==sig==0 else 2 if row<2 or (row==3 and not sig) else 1
                    self.assertEqual(rank,expected)

    def test_permutation_image_need_not_be_faithful(self):
        hs=subgroup_reps()
        found=[]
        for n in range(1,10):
            for blocks in combinations_with_replacement(hs,n):
                if sum(18//len(h) for h in blocks)!=9:
                    continue
                act=union(*(action_on_cosets(h) for h in blocks))
                if shape(act[R])!=(1,2,6) or any((9-len(cycles(p)))%2 for p in act.values()):
                    continue
                found.append((len(set(act.values())),shape(act[B])))
        expected=[(len({p for p,v in act.values()}),shape(act[B][0]))
                  for row in range(4) for act in [next(lifts(row))[2]]]
        self.assertCountEqual(found,expected)
        self.assertEqual([len(tuple(lifts(i))) for i in range(4)],[9,3,3,8])
        for lam,sig,act in lifts(3):
            self.assertNotEqual((lam,sig),(0,0))
            self.assertEqual({g for g,(p,v) in act.items() if p==tuple(range(9))},generated(T))
            self.assertTrue(any(act[T][1]))

    def test_complete_protected_spectra(self):
        corners={(0,0):1,(0,3):1,(3,0):1,(3,3):1}
        for row in range(4):
            for lam,sig,act in lifts(row):
                with self.subTest(row=row,lam=lam,sig=sig):
                    tally=Counter()
                    for g,a in product(sorted({min(cl(g)) for g in GROUP}),range(3)):
                        tally.update(projection_dims(act,g,a))
                    if row<2 and lam:
                        h,k=4,16
                    elif row==0 and not sig:
                        h,k=1,49
                    elif row<2 or (row==3 and not sig):
                        h,k=1,25
                    elif not lam:
                        h,k=3,27
                    else:
                        h,k=3,15
                    self.assertEqual(tally,corners|{(1,1):k,(2,2):k,(1,2):h,(2,1):h})

    def test_single_orbit(self):
        triples={(r,b,a) for r,b,a in product(cl(R),cl(B),cl(A)) if mul(mul(r,b),a)==E}
        diagonal={tuple(mul(mul(h,g),inv(h)) for g in (R,B,A)) for h in GROUP}
        self.assertEqual(len(triples),6)
        self.assertEqual(triples,diagonal)


if __name__=="__main__":
    unittest.main()
