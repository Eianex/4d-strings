"""Odd fifth-momentum charge traces and a bulk light-field bound."""
import unittest
from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import comb, lcm, prod

from sympy import ZZ, Integer, Matrix, eye
from sympy import Rational as R
from sympy.matrices.normalforms import smith_normal_decomp

from test_mixed_six_a24_one_cycle_discs import enumerate_ellipsoid
from test_mixed_six_a24_phi6_complement import coordinates, gram, ibasis, projector
from test_mixed_six_a24_phi6_elliptic_fi import (
    D6,
    MODES,
    SUPPORT,
    VAC,
    G,
    average,
    census,
    charge,
    chiral,
    marked_fibers,
    reduce_basis,
    short_fields,
    vsum,
)
from test_mixed_six_a24_phi6_elliptic_radius import plane


def affine(M,b):
    d=lcm(*(x.q for x in M),*(x.q for x in b))
    D,U,V=smith_normal_decomp((d*M).applyfunc(Integer),domain=ZZ)
    rk=M.rank()
    rhs=U*(d*b)
    assert not any(rhs[rk:]) and all((rhs[i]/D[i,i]).q==1 for i in range(rk))
    return V[:,:rk]*Matrix([rhs[i]/D[i,i] for i in range(rk)]),V[:,rk:]


@cache
def class_map(k):
    g,L,*_=chiral()
    c,s=plane()
    a=(s+c)/3
    T=g**(6-k)
    M=coordinates(L,(eye(32)-T)*L)
    d,_=affine(M,coordinates(L,a))
    d=L*d
    assert (eye(32)-T)*d==a
    v=average(g,k)*d
    p0=marked_fibers()[k-1]
    result={}
    for p0k in census(k):
        p=Matrix(p0k)
        delta=(-v.T*G*(p-p0))[0]%1
        assert delta in (0,R(1,2))
        result[p0k]=int(2*delta)
    return result


@cache
def localized(k):
    tags=class_map(k)
    table=defaultdict(Counter)
    g,*_=chiral()
    short=frozenset(q for q,s in short_fields(3) if s==1) if k==3 else ()
    for p,(q,o,n,m) in census(k).items():  # noqa: B007
        if k==1 or o==3:
            assert tags[tuple(g*Matrix(p))]==tags[p]
            table[tags[p]][q] += R(m,o)
        elif q in short:
            table[tags[p]][q] += m
    assert all(R(m).q==1 for row in table.values() for m in row.values())
    return table


def traces(k,j):
    row=localized(k)[j]
    return tuple(sum(q[i]*m for q,m in row.items()) for i in range(18))


def support_tags():
    rev=defaultdict(set)
    tags=class_map(1)
    for p,(q,_,_,_) in census(1).items():
        rev[q].add(tags[p])
    return tuple(next(iter(rev[q])) for q in SUPPORT if len(rev[q])==1)


@cache
def light_odd_bulk(k):
    g,L,_,PL,PR,_=chiral()
    c,s=plane()
    a=(s+c)/3
    N=(eye(32)-g**3).col_join(PR-projector(s))
    target=a.col_join(Matrix.zeros(32,1))
    H=L if k==0 else ibasis(average(g,2)*L)
    anchor=Matrix.zeros(32,1) if k==0 else marked_fibers()[1]
    v,K=affine(N*H,target-N*anchor)
    p0=anchor+H*v-a/2
    assert p0==g**3*p0==PL*p0
    C=reduce_basis(H*K)
    H0=gram(C)
    shift=H0.inv()*C.T*G*p0
    res=p0-C*shift
    h0=0 if k==0 else VAC[k]
    modes=() if k==0 else MODES[k]
    outs=Counter()
    for x in enumerate_ellipsoid(H0,shift,2-2*h0-gram(res)[0]):
        p=p0+C*x
        n=1-h0-gram(p)[0]/2
        if k==0 and not any(p):
            continue  # Possible massless neutral oscillators have charge zero.
        amount=sum(prod(comb(j+m-1,m) for m,(_,j) in zip(occ,modes, strict=False))
                   for occ in product(*(range(int(n/r)+1) for r,_ in modes))
                   if sum(m*r for m,(r,_) in zip(occ,modes, strict=False))==n)
        if amount:
            outs[charge(p)]+=amount
    return outs


class TestA24EllipticOddFI(unittest.TestCase):
    def test_exact_reflected_charge_classes_and_support(self):
        for k,counts,last,external in ((1,(96,89),(-48,-53),(-960,-520)),
                                      (3,(62,71),(0,-27),(-48,24))):
            self.assertEqual(tuple(sum(localized(k)[j].values()) for j in (0,1)),counts)
            self.assertEqual(tuple(traces(k,j)[-1] for j in (0,1)),last)
            self.assertEqual(tuple(traces(k,j)[13] for j in (0,1)),external)
        self.assertEqual(support_tags(),(0,0,1,1,1,0))
        v=vsum(tuple(d*(-1)**j for d,j in zip(D6,support_tags(), strict=False)),SUPPORT)
        self.assertEqual(48*v[13],2896)
        for k,q in ((1, charge(marked_fibers()[0])),(3, charge(marked_fibers()[2]))):
            self.assertEqual({class_map(k)[p] for p,(q0,_,_,_) in census(k).items() if q0==q},{0})

    def test_odd_tadpole_light_bulk_bound(self):
        self.assertEqual(light_odd_bulk(0),{})
        bulk=light_odd_bulk(2)
        self.assertEqual(sum(bulk.values()),64)
        self.assertEqual(sum(abs(q[13])*m for q,m in bulk.items()),1328)
        self.assertEqual({q[-1] for q in bulk},{-2})
        # Both possible relative sign conventions for the origin tags.
        res=2896+traces(1,0)[13]-traces(1,1)[13]
        diff3=traces(3,0)[13]-traces(3,1)[13]
        self.assertEqual(set(res+u*diff3 for u in (-1,1)),{2384,2528})
        self.assertGreater(min(abs(res+u*diff3) for u in (-1,1)),1328)
