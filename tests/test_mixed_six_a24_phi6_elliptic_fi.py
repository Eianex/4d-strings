"""Finite charge census and D-flat support on the norm-12 elliptic locus."""
import unittest
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, lcm, prod

from sympy import Integer, Matrix, zeros
from sympy import Rational as R

from test_mixed_six_a24_alt_fi import D6, SUP6, TR, ch, ell, vsum
from test_mixed_six_a24_cusp import G, ibasis, kernel
from test_mixed_six_a24_one_cycle_alt_yukawa import A, P, opposing
from test_mixed_six_a24_one_cycle_discs import ch as narain_charge
from test_mixed_six_a24_one_cycle_discs import chargevec, enumerate_ellipsoid, signvec
from test_mixed_six_a24_one_cycle_locus import label, orbit
from test_mixed_six_a24_one_cycle_yukawa import SHIFT
from test_mixed_six_a24_phi2_duality import frames
from test_mixed_six_a24_phi6_chiral_graph import average, chiral
from test_mixed_six_a24_phi6_complement import atlas, gram
from test_mixed_six_a24_phi6_right_ground import a_seeds
from test_mixed_six_a24_projected_index import V_R, dot
from test_mixed_six_a24_spectator_shift import glue, shells
from test_mixed_six_a24_toral_yukawa import WA, WD, fermions, right_bosons

B=(frames()[3]+frames()[4])[:,1]
VAC={1:R(17,72),2:R(1,9),3:R(1,8)}
MODES={1:((R(1,3),1),(R(1,2),2),(R(2,3),1)),
       2:((R(1,3),1),(R(2,3),1)),3:((R(1,2),2),)}


def charge(p):
    # First 17 charges use units 1/60. Last entry is 6 q_b.
    return tuple(narain_charge(p))+(6*(B.T*G*p)[0],)


def is_colored(q):
    return len(set(q[1:12]))>1


def marked_fibers():
    def f(row):
        return chargevec(narain_charge(Matrix([R(x,60) for x in row]+[0]*7)))
    return (f(P)+5*B/12,f(opposing(P,A))+signvec((R(1,3),R(1,3),0))+B/3,
            Matrix(max(a_seeds(),key=lambda a:a[1]+a[0]))+B/4)


def reduce_basis(M):
    d=lcm(*(x.q for x in M))
    _,V=(d*M).applyfunc(Integer).T.lll_transform()
    return M*V.T


@cache
def census(k):
    g,L,_,PL,PR,_=chiral()
    anchor=marked_fibers()[k-1]
    E=average(g,k)
    M=ibasis(E*L)
    C=reduce_basis(M*kernel(PR*M))
    z=gram(C).inv()*C.T*G*anchor
    assert C*z==anchor and PL*anchor==anchor and E*anchor==anchor
    H=gram(C)
    out={}
    for x in enumerate_ellipsoid(H,z,2-2*VAC[k]):
        p=C*(z+x)
        n=1-VAC[k]-(p.T*G*p)[0]/2
        modes=MODES[k]
        amount=sum(prod(comb(j+m-1,m) for m,(_,j) in zip(occ,modes, strict=False))
                   for occ in product(*(range(int(n/r)+1) for r,_ in modes))
                   if sum(m*r for m,(r,_) in zip(occ,modes, strict=False))==n)
        if amount:
            orb=next(j for j in range(1,7) if g**j*p==p)
            out[tuple(p)]=(charge(p),orb,n,amount)
    return out


@cache
def untwisted():
    g,L,_,PL,_,_=chiral()
    C=reduce_basis(atlas(PL,L))
    return frozenset(tuple(C*x) for x in enumerate_ellipsoid(gram(C),zeros(22,1),2,shell=True))


@cache
def short_phases(sector,norm=7200):
    """Trace of the zero transverse-momentum projector by toral lift eigenvalue."""
    k=-sector
    shift=R(dot(SHIFT,SHIFT),36)-1
    out=defaultdict(Counter)
    for p in shells(SHIFT,k,norm=norm):
        rows=tuple(orbit(p,sector))
        m=R(sum(label(t,sector)==(0,0) for t in rows),len(rows))
        if not m:
            continue
        for rp in right_bosons(k,*glue(SHIFT,p,k)):
            phase=(R(dot(p,SHIFT),360)-dot(rp,WA+WD)-k*shift/2)%1
            out[ch(p)][phase]+=m
    return dict(out)


def short_fields(k):
    spins={R(dot(r,V_R)%1):(-1 if r[0]>0 else 1) for r in fermions(-k)}
    for q,orb,n,m in census(k).values():
        if orb!=1:
            continue
        assert m==1
        b=q[-1]
        if k==2:
            assert b in (-8,4)
            lower=short_phases(k,4800).get(q[:17])
            if lower:
                assert sum(lower.values())==1
                phase=next(iter(lower))
                phase=(phase+(-R(1,6) if b==-8 else R(1,3)))%1
            else:
                assert b==4 and n==0
                a=short_phases(k)[q[:17]]
                assert sum(a.values())==1
                phase=next(iter(a))
        else:
            assert k==3 and n==0 and b in (-3,3)
            a=short_phases(k)[q[:17]]
            assert sorted(a.values())==[1,1]
            (plus,minus),=tuple((u,v) for u in a for v in a if (u-v)%1==R(1,3))
            phase=plus if b==3 else minus
        if phase in spins:
            yield q,spins[phase]


def b_trace():
    q1=sum(q[-1]*m for q,_,_,m in census(1).values())
    q2=sum(q[-1]*s for q,s in short_fields(2))
    q3=sum(q[-1] for q,s in short_fields(3) if s==1)
    # Long k2 orbits are vectorlike across k2 and k4; for k3
    # keep one helicity and exploit the q_b reversal in those orbits.
    q3long=sum(q[-1]*R(m,orb) for q,orb,_,m in census(3).values() if orb==3)
    spins={R(dot(r,V_R)%1) for r in product((F(-1,2),F(1,2)),repeat=4)
           if r[0]<0 and sum(r)%2==0}
    # g acts on the fixed b-root with phase +/-1/6 and on each
    # q_b=+/-1 root pair with the two roots of exp(4 pi i q_b/3).
    q0=sum(6*q for q,ps in ((2,(R(1,6),)),(-2,(R(5,6),)),
             (1,(R(1,3),R(5,6))),(-1,(R(2,3),R(1,6))))
           for p in ps if p in spins)
    return (q0,q1,q2,q3+q3long)


U=tuple(F(x) for x in (5,5,-7,5,-1,-1))
SUPPORT=tuple(q[:17]+(b,) for q,b in zip(SUP6,U, strict=False))


def bounds_sets():
    u={charge(Matrix(p)) for p in untwisted()}|{(0,)*18}
    out={0:u,5:set()}
    for k in (1,2,3):
        out[k]={q for q,_,_,_ in census(k).values()}
    out[4]={tuple(-x for x in q) for q in out[2]}
    return out


def marked_legs():
    legs=tuple((k,charge(p)) for k,p in enumerate(marked_fibers(),1))
    return legs+((2,legs[1][1][:-1]+(-8,)),(3,legs[2][1][:-1]+(-9,)))


def conservative_selection(legs=None):
    ds=bounds_sets()
    legs=marked_legs() if legs is None else legs
    weights=tuple(-ell(q) for q in SUPPORT)
    assert min(weights)>0
    m=max(ell(q) for z in ds.values() for q in z)
    bound=max(m,*(m+ell(q) for _,q in legs))
    f,mass=[],[]
    def powers(c,i=0):
        if i==len(weights):
            yield ()
        else:
            for j in range(c//weights[i]+1):
                for rest in powers(c-j*weights[i],i+1):
                    yield (j,*rest)
    n=0
    for d in powers(bound):
        n+=1
        k=sum(d)
        if not k:continue  # noqa: E701
        v=vsum(d,SUPPORT)
        target=tuple(-x for x in v)
        if target in ds[-k%6]:
            f.append((d,-k%6,target))
        for l,q in legs:  # noqa: E741
            other=tuple(-a-b for a,b in zip(v,q, strict=False))
            if other in ds[-(k+l)%6]:
                mass.append((d,l,q,other))
    return n,f,mass


class TestA24EllipticFI(unittest.TestCase):
    def test_exact_shells_roots_and_d_term(self):
        for k,r,n in ((1,1,185),(2,2,76),(3,3,408)):
            d=census(k)
            self.assertEqual(sum(m for _,_,_,m in d.values()),n)
            self.assertLessEqual({orb for _,orb,_,_ in d.values()},{1,r})
        self.assertEqual(len(untwisted()),168)
        g,*_=chiral()
        fixed=[Matrix(p) for p in untwisted() if g*Matrix(p)==Matrix(p)]
        self.assertEqual(len(fixed),164)
        fixed_no_R=[p for p in fixed if (B.T*G*p)[0]==0]
        self.assertEqual(len(fixed_no_R),162)
        nonfixed=[Matrix(p) for p in untwisted() if g*Matrix(p)!=Matrix(p)]
        self.assertEqual(Counter((B.T*G*p)[0] for p in nonfixed),{-1:2,1:2})
        self.assertEqual(sum((sum(p[i]*SHIFT[i] for i in range(25))/6)%1==0
                             for p in fixed_no_R),110)
        self.assertTrue(all(not is_colored(q) for q in SUPPORT))
        self.assertTrue(all(any(q==v for v,_,_,_ in census(1).values()) for q in SUPPORT))
        target=tuple(-F(x,48) for x in (*ch(TR),-240))
        self.assertEqual(vsum(D6,SUPPORT),target)
        self.assertEqual(Matrix(SUPPORT).rank(),6)


    def test_trace_b_including_auxiliary_lower_shell(self):
        self.assertEqual(len(short_phases(2,4800)),3)
        self.assertEqual(len(short_phases(3)),36)
        tr=b_trace()
        self.assertEqual(tr,(-12,-101,-100,-27))
        self.assertEqual(sum(tr),-240)
        rgb1=sum(q[-1]*m for q,_,_,m in census(1).values() if is_colored(q))
        rgb2=sum(q[-1]*s for q,s in short_fields(2) if is_colored(q))
        rgb3=sum(q[-1] for q,s in short_fields(3) if s==1 and is_colored(q))
        self.assertEqual((rgb1,rgb2,rgb3),(-99,-88,-33))
        self.assertEqual(12*R(rgb1+rgb2+rgb3,11),sum(tr))

    def test_conservative_terms_and_protected_entries(self):
        n,f,m=conservative_selection()
        self.assertEqual((n,f),(80,[]))
        self.assertEqual(len(m),1)
        powers,k,marked,partner=m[0]
        self.assertEqual((powers,k,marked[-1],partner[-1]),((1,0,0,0,0,0),3,-9,4))
        self.assertIn((partner,1),tuple(short_fields(2)))
        ac=[(o,m) for q,o,n,m in census(3).values() if q==marked]
        self.assertEqual(ac,[(3,1)]*3)
        qc=[(o,m) for q,o,n,m in census(2).values() if q==partner]
        self.assertEqual(qc,[(1,1)])
        p=[(o,n,m) for q,o,n,m in census(1).values() if q==SUPPORT[0]]
        self.assertEqual(p,[(1,0,1)])
        self.assertEqual(conservative_selection(((2,partner),))[2],
                         [(powers,2,partner,marked)])
        self.assertTrue(all(Matrix(SUPPORT).col_join(Matrix([q])).rank()==7
                            for _,q in marked_legs()))
        # In the right diagonal control a trivial Z3 and nontrivial
        # binary character sum to 2*(-1) over the shortest shell.
        t=R(1,6)
        bound=2*t+6*t**3+6*t**4+6*t**7*(3-2*t**4)/(1-t**4)**2
        self.assertLess(bound,R(2,5))
