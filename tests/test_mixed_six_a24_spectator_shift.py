"""Exact new Wilson shift, two marked oscillators, and modular cross-check."""
import unittest
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import isqrt

from test_mixed_six_a24_cartan_vacua import relative_weight, twist_weight
from test_mixed_six_a24_colour_shell import PAIRS
from test_mixed_six_a24_projected_index import (
    LEFT_WEIL,
    RIGHT_WEIL,
    V_R,
    ZERO,
    B,
    K,
    conj,
    dot,
    eta_leading,
    gamma,
    irrep_right,
    modular_theta,
    modular_word,
    root,
)
from test_mixed_six_a24_toral_yukawa import (
    WA,
    WD,
    fermions,
    prim_grade,
    right_bosons,
)

NORM=7200
BASE=(0,1,2,-3,-2,-1)*2
NEW=BASE+(-2,-1,-1,1,0,0,0)+(0,3)*3


@cache
def shells(b,k,norm=NORM,ground_filter=True):
    out=[]
    k=k%6
    m=isqrt(norm)
    for j in range(5):
        partial=[]  # noqa: F841
        cs=[[(x,n) for n in range(-9,10) if abs(x:=60*n+12*j+10*k*v)<=m]
            for v in b[:19]]
        ps=[[(d,x) for d in range(-7,8) if 2*(x:=30*d+5*k*(b[i]-b[j]))**2<=norm]
            for i,j in PAIRS]

        def extend(i,values,ss,nn,integer_sum):
            if i<len(cs):  # noqa: B023
                for x,n in cs[i]:  # noqa: B023
                    if nn+x*x<=norm:
                        extend(i+1,values+(x,),ss+x,nn+x*x,integer_sum+n)
                return
            if ss%6:
                return
            mid=-ss//6
            remains=norm-nn-6*mid**2
            if remains<0:
                return
            for pairs in product(*ps):  # noqa: B023
                if ground_filter and k in (2,4) and len({d%2 for d,x in pairs})!=1:
                    continue
                if ground_filter and k==3 and (integer_sum+5*j)%3:  # noqa: B023
                    continue
                if (sum(d for d,x in pairs)+integer_sum+5*j)%2:  # noqa: B023
                    continue
                if 2*sum(x*x for d,x in pairs)==remains:
                    out.append(values+tuple(y for d,x in pairs for y in (mid+x,mid-x)))
        extend(0,(),0,0,0)
    return tuple(out)


def glue(b,p,k):
    k%=6
    j=(p[0]%60)//12
    ns=[(x-12*j-10*k*v)//60 for x,v in zip(p[:19],b[:19], strict=False)]
    assert all(x==60*n+12*j+10*k*v for x,n,v in zip(p[:19],ns,b[:19], strict=False))
    ds=[F(p[i]-p[j],60)-F(k*(b[i]-b[j]),6) for i,j in PAIRS]
    assert all(x.denominator==1 for x in ds)
    t=-sum(ns)-5*j
    a,b=ds[:2]
    c=t-a-b
    coord=((a-F(t,3))/2%1,(-c+F(t,3))/2%1)
    for i,j,r in product(range(3),range(2),range(2)):
        if ((F(2*i,3)+F(j,2))%1,(F(i,3)+F(r,2))%1)==coord:
            return i,j+2*r
    raise AssertionError(coord)


@cache
def projected(b,k,norm=NORM,excess=F(0)):
    sh=shells(b,k,norm,not excess)
    delta=F(dot(b,b),36)-1
    d={}
    for p in sh:
        a,j=glue(b,p,k)
        d[p]=tuple((r,s) for r,s in product(right_bosons(k,a,j,excess),fermions(k))
                   if (F(dot(p,b),360)-dot(r,WA+WD)-dot(s,V_R)-k*delta/2)%1==0)
    return d


def cubic(b):
    sh={k:{p: [x for x in v if x[1][0]<0] for p,v in projected(b,-k).items()}
        for k in (1,2,3)}
    hits=[]
    left=Counter()
    for p,q in product(sh[1],sh[2]):
        a=tuple(-x-y for x,y in zip(p,q, strict=False))
        for u,v,w in product(sh[1][p],sh[2][q],sh[3].get(a,())):
            left[prim_grade(p)]+=1
            if all(x+y+z==0 for x,y,z in zip(u[0],v[0],w[0], strict=False)):
                hits.append((p,q,a,u,v,w))
    return left,hits


K2_GROUPS=tuple(tuple(range(i,i+3)) for i in (0,3,6,9))
K3_GROUPS=tuple((i,i+1) for i in range(0,12,2))+PAIRS[:2]
K2_SWAPS=tuple((i,i+3) for i in (0,1,2,6,7,8))+PAIRS[:2]


def grade(p,groups):
    return sum(relative_weight(tuple(p[i] for i in g))-twist_weight(len(g))
               for g in groups)


def witness():
    _,hits=cubic(NEW)
    return next(t for t in hits if prim_grade(t[0])==F(1,6)
                and grade(t[1],K2_GROUPS)==F(1,3)
                and all(t[2][i]==t[2][i+2]==t[2][i+4] for i in (0,1,6,7)))


def modular_matter(b,k):
    ys,deg={1:(tuple(range(6)),0),2:((1,3,5),1),3:((1,2,4,5),2)}[k]
    out={}
    for y in ys:
        g=gamma(k,y)
        word=modular_word(g)
        a,c,vec=modular_theta(word,(1,)+(0,)*11,LEFT_WEIL,22,F(dot(b,b),36))
        assert a%6==(-k)%6 and c%6==y
        exp_l,eta_l=eta_leading(g,((1,22),))
        assert exp_l+1==F(1,12)
        _,_,rv=modular_theta(word,(0,1,-1,0),RIGHT_WEIL,4,F(7,18))
        f,eta_f=eta_leading(g,((1,4),))
        r,eta_r=eta_leading(g,((1,-2),(2,1),(6,1)))
        right=[ZERO,ZERO]
        for s in fermions(a):
            ns=tuple(x-a*v for x,v in zip(s,V_R, strict=False))
            assert dot(s,s)/2+f+r==F(1,12)
            h=int(s[0]>0)
            right[h]-=conj(rv[irrep_right(ns)]*root(c*dot(s,V_R))*eta_f*eta_r)
        # Reconstruct the binary/ternary class in the conventional order.
        from test_mixed_six_a24_projected_index import LEFT_INDEX
        for p in shells(b,a):
            i,d=glue(b,p,a)
            j,u=d%2,d//2
            cls=LEFT_INDEX[((F(2*i,3)+F(j,2))%1,(F(i,3)+F(u,2))%1)]
            phase=vec[cls]*root(c*F(dot(p,b),360))*eta_l
            out[p]=tuple(t+phase*s for t,s in zip(out.get(p,(ZERO,ZERO)),right, strict=False))
    return {p:tuple((x+K(deg*(6-len(ys))))/K(6) for x in z) for p,z in out.items()}


def modular_primitive(b):
    return modular_matter(b,1)


class TestA24SpectatorShift(unittest.TestCase):
    def test_allowed_shift_and_crosscheck_at_primitive_order(self):
        self.assertEqual(sum(NEW),0)
        self.assertEqual({sum(NEW[i] for i in pp) for pp in PAIRS},{3})
        self.assertEqual(dot(NEW,NEW),72)
        self.assertEqual(NEW[:12],B[:12])
        self.assertEqual(NEW[19:],B[19:])
        for k,n in ((1,6),(2,3),(3,2)):
            self.assertEqual((n*k*k*F(dot(NEW,NEW),72)).denominator,1)
        toral=projected(NEW,-1)
        mod=modular_primitive(NEW)
        self.assertEqual({p:tuple(K(sum((s[0]>0)==bool(i) for _,s in v))
                                  for i in range(2))
                          for p,v in toral.items()},mod)
        self.assertEqual({h for h in mod.values()},{(K(1),K(0))})
        self.assertEqual(Counter(prim_grade(p) for p in toral),
                         {F(0):64,F(1,6):32})

    def test_exact_cubics_and_two_modes_for_explicit_witness(self):
        left,hits=cubic(NEW)
        self.assertEqual(left,{F(0):56,F(1,6):40})
        self.assertEqual(Counter(prim_grade(t[0]) for t in hits),left)
        p,q,a,*_=witness()
        self.assertEqual(prim_grade(p),F(1,6))
        self.assertEqual(grade(a,K3_GROUPS),0)
        active=tuple((i,j) for i,j in K2_SWAPS if q[i]!=q[j])
        self.assertEqual(len(active),2)
        self.assertTrue(all(i<12 and abs(q[i]-q[j])==60 for i,j in active))
        flip=list(q)
        for i,j in active:
            flip[i],flip[j]=flip[j],flip[i]
        self.assertEqual(grade(q,K2_GROUPS),F(1,3))
        self.assertEqual(grade(flip,K2_GROUPS),F(1,3))
        self.assertEqual(sum(q[i]-q[j] for i,j in K2_SWAPS),0)
        # Both zero-mode assignments have oscillator grade 1/3.
        # Old-basis overlap of either Hadamard-balanced assignment is 1/2.
        self.assertEqual(sum(F(1,4) for _ in (q,flip)),F(1,2))

    def test_persistent_su3_does_not_colour_the_primitive_multiplets(self):
        zeros = tuple(i for i in range(12,19) if NEW[i]==0)
        self.assertEqual(zeros,(16,17,18))
        self.assertTrue(all(len({p[i] for i in zeros})==1 for p in projected(NEW,-1)))
        # h0=1/2 for the eight length-two cycles. An additional 1/2
        # would require all conserved fixed momenta to vanish.
        self.assertEqual(sum(twist_weight(len(g)) for g in K3_GROUPS),F(1,2))
        self.assertEqual(F(3*(NEW[12]-NEW[13]),6)%1,F(1,2))
        self.assertTrue(all((F(p[12]-p[13],60)%1)==F(1,2) for p in projected(NEW,-3)))


if __name__=='__main__':
    unittest.main()
