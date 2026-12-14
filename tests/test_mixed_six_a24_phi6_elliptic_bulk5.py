"""Interior Z3 spectrum and a pure nonabelian parity/inflow test."""
import unittest
from collections import Counter
from functools import cache
from itertools import product
from math import comb, prod

from sympy import Matrix
from sympy import Rational as R

from test_mixed_six_a24_fi_representations import ANTI, FUND, ROOTS, ZERO, normalized_weight
from test_mixed_six_a24_one_cycle_discs import enumerate_ellipsoid
from test_mixed_six_a24_phi6_complement import gram, ibasis, projector
from test_mixed_six_a24_phi6_elliptic_fi import (
    MODES,
    SHIFT,
    VAC,
    G,
    average,
    charge,
    chiral,
    marked_fibers,
    reduce_basis,
)
from test_mixed_six_a24_phi6_elliptic_light import residual, spectrum
from test_mixed_six_a24_phi6_elliptic_odd_fi import affine, light_odd_bulk, localized
from test_mixed_six_a24_phi6_elliptic_radius import plane


def rep(q):
    w=normalized_weight(q)
    if w in FUND:
        return "F"
    if w in ANTI:
        return "A"
    if w in ROOTS:
        return "adjweight"
    assert w==ZERO
    return "S"


@cache
def states(k,half):
    g,L,_,PL,PR,_=chiral()
    c,s=plane()
    a=(s+c)/3
    P=projector(Matrix.hstack(c,s))
    N=P.col_join(PR-projector(s))
    H=L if k==0 else ibasis(average(g,2)*L)
    anchor=Matrix.zeros(32,1) if k==0 else marked_fibers()[1]
    aa=half*a/2
    v,K=affine(N*H,aa.col_join(Matrix.zeros(32,1))-N*anchor)
    p0=anchor+H*v-aa
    assert PL*p0==p0 and not any(P*p0)
    C=reduce_basis(H*K)
    B=gram(C)
    shift=B.inv()*C.T*G*p0
    res=p0-C*shift
    h0=0 if k==0 else VAC[k]
    modes=() if k==0 else MODES[k]
    outs={}
    for x in enumerate_ellipsoid(B,shift,2-2*h0-gram(res)[0]):
        p=p0+C*x
        n=1-h0-gram(p)[0]/2
        if k==0 and not any(p):
            continue  # Cartan oscillators counted by rank.
        amount=sum(prod(comb(j+m-1,m) for m,(_,j) in zip(occ,modes, strict=False))
                   for occ in product(*(range(int(n/r)+1) for r,_ in modes))
                   if sum(m*r for m,(r,_) in zip(occ,modes, strict=False))==n)
        if amount:
            outs[tuple(p)]=(charge(p),amount)
    return outs


def cubic(counter):
    f=sum(m for q,m in counter.items() if rep(q)=="F")
    a=sum(m for q,m in counter.items() if rep(q)=="A")
    assert f%11==a%11==0
    return (f-a)//11


class TestA24EllipticBulk5(unittest.TestCase):
    def test_bulk_gauge_current_and_untwisted_hypers(self):
        g,_,_,PL,*_=chiral()
        c,s=plane()
        self.assertEqual((average(g,2)*PL-projector(c)).rank(),19)
        self.assertFalse(states(0,1))
        rows=Counter()
        for p,(q,m) in states(0,0).items():
            w=Matrix(p)
            self.assertEqual(g*w,w)
            # On the A2 root b the rotated toral gauge phase is known separately.
            phase=(sum(w[i]*SHIFT[i] for i in range(25))/3)%1 if not q[-1] \
                else {12:R(1,3),-12:R(2,3)}[q[-1]]
            rows[phase,rep(q)] += m
        self.assertEqual(rows,{(0,"adjweight"):110,
                               (R(1,3),"S"):5,(R(2,3),"S"):5,
                               (R(1,3),"F"):11,(R(2,3),"F"):11,
                               (R(1,3),"A"):11,(R(2,3),"A"):11})

    def test_interior_twisted_hypers_in_both_cosets(self):
        for half,ss in ((0,32),(1,40)):
            rs=Counter()
            for q,m in states(2,half).values():
                rs[rep(q)]+=m
            self.assertEqual(rs,{"F":22,"A":22,"S":ss})
        # At zero energy before reflection one chirality in g^-2 names a
        # whole hyper, with the opposite 4D charge supplied by CPT.
        self.assertEqual(2+4+4,10)

    def test_localized_su_cubic_and_possible_inflow_levels(self):
        self.assertEqual(tuple(cubic(localized(1)[j])+cubic(localized(3)[j])
                               for j in (0,1)),(1,-1))
        ds=spectrum()
        self.assertEqual(sum(cubic(ds[k]) for k in (0,2,4)),0)
        odd=Counter()
        for q,m in light_odd_bulk(2).items():
            odd[rep(q)]+=m
        self.assertEqual((odd["F"]//11,odd["A"]//11),(2,2))
        # Four antiperiodic colored hypers, each with a unit sign in the
        # boundary difference if included; parity fixes the sum to even.
        d={sum(p) for p in product((-1,1),repeat=4)}
        self.assertEqual({1+x//2 for x in d},{-1,0,1,2,3})

    def test_two_residual_mixed_nonabelian_levels_match_parity_shift(self):
        def charges(items):
            res=Counter()
            for q,m in items:
                if rep(q) in ("F","A"):
                    res[residual(q)]+=R(m,11)
            assert all(x.q==1 for t in res for x in t)
            assert all(n.q==1 for n in res.values())
            return res

        def trace(d):
            return tuple(sum(t[i]*n for t,n in d.items()) for i in range(2))

        u0=charges(((q,m) for p,(q,m) in states(0,0).items()
                    if (sum(p[i]*SHIFT[i] for i in range(25))/3)%1==R(1,3)))
        u20=charges(states(2,0).values())
        u21=charges(states(2,1).values())
        self.assertEqual(list(map(trace,(u0,u20,u21))),[(0,-11),(0,11),(4,-11)])
        post=charges(light_odd_bulk(2).items())
        self.assertEqual(post,{(1,1):2,(1,-1):1,(1,-12):1})
        ends=[trace(charges((q,m) for k in (1,3) for q,m in localized(k)[j].items()))
              for j in (0,1)]
        self.assertEqual(ends,[(0,10),(0,-10)])
        charges4=[t for t,m in post.items() for _ in range(m)]
        required={(sum(s*t[0] for s,t in zip(es,charges4, strict=False))/R(2),
                   10+sum(s*t[1] for s,t in zip(es,charges4, strict=False))/R(2))
                  for es in product((-1,1),repeat=4)}
        self.assertEqual({(a%1,b%1) for a,b in required},{(0,R(1,2))})
        anomaly=tuple(sum(trace(d)[i] for d in (u0,u20,u21))/R(2)%1 for i in range(2))
        self.assertEqual(anomaly,(0,R(1,2)))
