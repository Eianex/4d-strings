"""Exact modular helicity traces and Cartan anomaly for the A24 lift."""
import unittest
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from math import gcd

import numpy as np
from sympy import QQ, Matrix

from test_mixed_six_a24_colour_shell import BLOCKS, PAIRS, B, semisimple_weights, shell

K=QQ.cyclotomic_field(144)
Z=K.unit
ZERO,ONE=K.zero,K.one
V_R=(F(0),F(1,6),F(1,3),F(-1,2))
RIGHT_D=((0,0,0,0),(1,0,0,0),(F(1,2),)*4,(-F(1,2),)+(F(1,2),)*3)
FGRAM=Matrix([[4,-2],[-2,4]])
LEFT_D=tuple(sorted({tuple(F(t)%1 for t in FGRAM.inv()*Matrix(x))
                     for x in product(range(6),repeat=2)}))
LEFT_INDEX={x:i for i,x in enumerate(LEFT_D)}


@cache
def root(x):
    k=(144*x)%144
    assert F(k).denominator==1,k
    return Z**int(k)


def conj(x):
    out=ZERO
    for a in x.to_list():
        out=out*root(F(-1,144))+K(a)
    return out


def dot(x,y):
    return sum(a*b for a,b in zip(x,y, strict=False))


def left_b(x,y):
    a,b=x
    c,d=y
    return -4*a*c-4*b*d+2*a*d+2*b*c


SQ2=root(F(1,8))+root(F(-1,8))
SQ3=root(F(1,12))+root(F(-1,12))


def weil(discr,bil,sqrt_det):
    return (tuple(bil(x,x)/F(2) for x in discr),
            tuple(tuple(root(bil(x,y))/sqrt_det for y in discr) for x in discr))


LEFT_WEIL=weil(LEFT_D,left_b,2*SQ3)
RIGHT_WEIL=weil(RIGHT_D,dot,K(2))


def modular_word(g):
    # Euclidean left reduction in U=[[0,1],[-1,0]] and T.
    a,b,c,d=g
    out=[]
    while c:
        q=a//c
        if q:
            out.append((False,q))
        out.append((True,1))
        a,b,c,d=-c,-d,a-q*c,b-q*d
    assert a==d and abs(a)==1
    if b:
        out.append((False,a*b))
    assert a==1,g  # all matrices selected below have positive final sign
    return out


def modular_theta(word,init,weil_data,rank,v2):
    qs,s_mat=weil_data
    vec=tuple(K(v) for v in init)
    a,b=0,1
    pref=ONE
    for swap,k in word:
        if swap:
            vec=tuple(sum((p*row[i] for p,row in zip(vec,s_mat, strict=False)),ZERO)
                      for i in range(len(vec)))
            pref*=root(F(rank,8)+a*b*v2)
            a,b=-b,a
        else:
            vec=tuple(v*root(k*q) for v,q in zip(vec,qs, strict=False))
            pref*=root(-k*a*a*v2/2)
            b+=k*a
    return a,b,tuple(pref*v for v in vec)


def dedekind(h,k):
    return sum(((F(j,k)-F(1,2))*(F(h*j%k,k)-F(1,2)) for j in range(1,k)), F(0))


def eta_multiplier_exponent(g):
    a,b,c,d=g
    if c<0:
        return F(1,4)+eta_multiplier_exponent(tuple(-k for k in g))
    if not c:
        return F(b,24) if d==1 else -F(1,4)-F(b,24)
    return F(a+d,24*c)-dedekind(d,c)/2-F(1,8)


def eta_leading(g,shape):
    exp=F(0)
    coeff=ONE
    a,b,c,d=g
    for ell,m in shape:
        h=gcd(ell*a,c)
        den=ell//h
        aa,cc=ell*a//h,c//h
        bb=next(j for j in range(den) if (ell*b-aa*j)%den==0 and (d-cc*j)%den==0)
        reduced=aa,(ell*b-aa*bb)//den,cc,(d-cc*bb)//den
        assert reduced[0]*reduced[3]-reduced[1]*reduced[2]==1
        rs={1:ONE,2:SQ2,3:SQ3,6:SQ2*SQ3}
        scale=rs[den]**m if m>=0 else ONE/(rs[den]**(-m))
        coeff*=scale*root(-m*(eta_multiplier_exponent(reduced)+F(bb,24*den)))
        exp-=F(m*h,24*den)
    return exp,coeff


def irrep_right(p):
    for i,w in enumerate(RIGHT_D):
        d=tuple(x-y for x,y in zip(p,w, strict=False))
        if all(F(x).denominator==1 for x in d) and sum(d)%2==0:
            return i
    raise AssertionError(p)


def left_class(p,k):
    j=(p[0]%60)//12
    ns=[(x-12*j-10*k*b)//60 for x,b in zip(p[:19],B[:19], strict=False)]
    assert all(x==60*n+12*j+10*k*b for x,n,b in zip(p[:19],ns,B[:19], strict=False))
    ds=[F(p[i]-p[j],60)+F(k,2) for i,j in PAIRS]
    assert all(d.denominator==1 for d in ds)
    t=-sum(ns)-5*j
    a,b=ds[:2]
    c=t-a-b
    return LEFT_INDEX[((a-F(t,3))/2%1,(-c+F(t,3))/2%1)]


@cache
def momenta(k):
    return [p for sh in shell(k%6,True) for p in sh]


def spin_ground(k):
    candidates=[]
    for v in V_R:
        vals=tuple(F(1,2)+n+k*v for n in range(-5,6))
        m=min(abs(x) for x in vals)
        candidates.append(tuple(x for x in vals if abs(x)==m))
    return product(*candidates)


def gamma(k,y):
    if k==1:
        return (0,1,-1,y)
    if k==2:
        return (1,(1-y)//2,-2,y)
    return (1,(1-y)//3,-3,y) if y%3==1 else (-1,(1+y)//3,-3,y)


def traces(k,y):
    g=gamma(k,y)
    word=modular_word(g)
    a,b,vec=modular_theta(word,(1,)+(0,)*11,LEFT_WEIL,22,F(7,3))
    assert a%6==(-k)%6 and b%6==y
    exp_l,eta_l=eta_leading(g,((1,22),))
    assert exp_l+1==F(1,12)
    _,_,right_v=modular_theta(word,(0,1,-1,0),RIGHT_WEIL,4,F(7,18))
    exp_f,eta_f=eta_leading(g,((1,4),))
    exp_b,eta_b=eta_leading(g,((1,-2),(2,1),(6,1)))
    right=[ZERO,ZERO]
    for r in spin_ground(a):
        u=tuple(x-a*v for x,v in zip(r,V_R, strict=False))
        assert dot(r,r)/2+exp_f+exp_b==F(1,12)
        i=int(r[0]>0)
        right[i]-=conj(right_v[irrep_right(u)]*root(b*dot(r,V_R))*eta_f*eta_b)
    out={}
    for p in momenta(a):
        ph=vec[left_class(p,a%6)]*root(b*F(dot(p,B),360))*eta_l
        out[p]=tuple(ph*x for x in right)
    return out


def projected_twisted():
    out={}
    for k,ys,deg in ((1,range(6),0),(2,(1,3,5),1),(3,(1,2,4,5),2)):
        tr=[traces(k,y) for y in ys]
        counts={}
        for p in momenta(-k):
            ns=tuple((sum((t[p][i] for t in tr),ZERO)+K(deg*(6-len(ys))))/K(6)
                     for i in range(2))
            assert all(x in [K(j) for j in range(3)] for x in ns),ns
            counts[p]=tuple(next(j for j in range(3) if n==K(j)) for n in ns)
        out[k]=counts
    return out


def projected_untwisted():
    out={}
    for block in (tuple(range(19)),*PAIRS):
        for i,j in permutations(block,2):
            p=[0]*25
            p[i],p[j]=60,-60
            u=F(dot(p,B),360)
            hs=[0,0]
            for r in product((F(-1,2),F(1,2)),repeat=4):
                if sum(r)%2==0 and (u-dot(r,V_R)).denominator==1:
                    hs[int(r[0]>0)]+=1
            out[tuple(p)]=tuple(hs)
    return out


class TestA24ProjectedIndex(unittest.TestCase):
    def test_exact_projection_and_integrality(self):
        for k,states in projected_twisted().items():
            counts=Counter(states.values())
            self.assertEqual(counts,{1:{(1,0):64},2:{(1,0):62,(0,1):70},
                                     3:{(1,1):24,(1,0):24,(0,1):24}}[k])
            if k in (2,3):
                for p,ns in states.items():
                    m=6*F(dot(p,B),360)
                    self.assertEqual(m.denominator,1)
                    if k==2:
                        self.assertEqual(ns,(1-int(m)%2,int(m)%2))
                    else:
                        self.assertEqual(ns,(int(m%3!=1),int(m%3!=2)))

    def test_exact_universal_gs_tensor(self):
        sec=projected_twisted()
        sec[0]=projected_untwisted()
        weights=Counter()
        for k,states in sec.items():
            for p,(neg,pos) in states.items():
                weights[p]+=(pos-neg)*(1 if k in (0,3) else 2)
        ps=[p for p,v in weights.items() if v]
        e=np.asarray(ps,dtype=np.int64)
        w=np.asarray([weights[p] for p in ps],dtype=np.int64)
        l=np.dot(w,e)  # noqa: E741
        self.assertEqual(len(ps),484)
        self.assertEqual(sum(abs(w)),680)
        self.assertEqual(tuple(l),tuple(960*b if i<19 else 0 for i,b in enumerate((0,2,1,0,-1,-2)*2+(0,1,-1,2,0,-2,0)+(0,)*6)))  # noqa: E501
        t=np.einsum('a,ai,aj,ak->ijk',w,e,e,e,optimize=True)
        p300=300*np.eye(25,dtype=np.int64)-12*np.ones((25,25),dtype=np.int64)
        for pair in PAIRS:
            v=np.zeros(25,dtype=np.int64);v[list(pair)]=1  # noqa: E702
            p300-=150*np.outer(v,v)
        v=np.zeros(25,dtype=np.int64);v[19:]=1  # noqa: E702
        p300+=50*np.outer(v,v)
        m=np.einsum('i,jk->ijk',l,p300)+np.einsum('j,ik->ijk',l,p300)+np.einsum('k,ij->ijk',l,p300)
        np.testing.assert_array_equal(t,m)
        for i in range(len(BLOCKS)):
            cubic=0
            for p in ps:
                for j,q in semisimple_weights(p):
                    if i==j:
                        cubic+=weights[p]*((q.count(60)==1)-(q.count(0)==1))
            self.assertEqual(cubic,0)


if __name__=="__main__":
    unittest.main()
