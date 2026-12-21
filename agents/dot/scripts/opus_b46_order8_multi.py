"""All exponent-eight multi-line groups preserving the inherited roots."""
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, product

import numpy as np
import sympy as sp
from opus_b46_even_equivalence import setup
from opus_b46_even_full_inventory import ints
from opus_b46_higher_geometry import phases, to6
from opus_b46_multi_even import base_data, span
from opus_b46_order4_multi import peel4, right_inverse
from opus_b46_order8 import descent, geo
from opus_b46_wilson_odd_even import a21


def groups8():
    V=[tuple(int(i==j) for i in range(6)) for j in (0,3,5)]
    vs=sorted(span(V)-{(0,)*6})
    seen=set()
    count=Counter()
    for x3,_,_ in phases(8):
        x=to6(x3)
        d=tuple(v%2 for v in x)
        for r in (1,2):
            for Y in combinations(vs,r):
                if len(span((d,*Y)))!=2**(r+1):
                    continue
                W=frozenset(tuple(v) for v in
                            np.array(list(product(range(8),*[range(2)]*r)))
                            @ np.array((x,*[tuple(4*z for z in y) for y in Y]))%8)
                if W in seen:
                    continue
                seen.add(W)
                count[r]+=1
                yield x,Y
    assert count=={1:36,2:6}
    print('exponent8 group counts',count,flush=True)


def matrices(x,Y):
    _,_,o,G,_,_,_,_=setup(0)
    B=sp.Matrix([x,*Y])*o.I.basis
    n=(8,*[2]*len(Y))
    A=sp.diag(*[sp.Rational(1,v) for v in n])*B
    ga=A*G*A.T
    r=len(n)
    pairs=list(combinations(range(r),2))
    choices=[]
    for i,j in pairs:
        assert (8*ga[i,j]).is_Integer
        vs=[]
        for c in range(0,8,8//n[i]):
            d=(int(8*ga[i,j])-c)%8
            if d%(8//n[j])==0:
                vs.append((c,d))
        assert len(vs)==2
        choices.append(vs)
    for cv in product(*choices):
        C=sp.diag(*[int(4*ga[i,i])%8 for i in range(r)])
        assert all((n[i]*C[i,i])%8==0 for i in range(r))
        for (i,j),(c,d) in zip(pairs,cv,strict=True):
            C[i,j],C[j,i]=c,d
        yield B,A,n,C


def canon(P,n=8):
    assert all(v.is_Integer for v in n*P)
    return a21._hnf_rows((n*P).applyfunc(int))/n


def fold(B,A,n,C,G):
    J=ints(B*G)%np.array(n)[:,None]
    R=right_inverse(J,n)
    ker=sp.eye(28)-sp.Matrix(J.T.tolist())*R
    assert np.all(ints(B*G*ker.T)%np.array(n)[:,None]==0)
    old=sp.Matrix.vstack(ker,sp.diag(*n)*R)
    lifts=A-C.T*sp.diag(*[sp.Rational(v,8) for v in n])*R
    P=canon(old.col_join(lifts))
    gram=P*G*P.T
    assert abs(gram.det())==1 and all(v.is_Integer for v in gram)
    assert all(gram[i,i]%2==0 for i in range(28))
    return P,R


@cache
def lookup():
    _,_,o,_,_,_,_,_=setup(0)
    xs=[to6(v) for v in product(range(8),repeat=3)]
    return {tuple(v):x for x,v in zip(xs,np.array(xs)@ints(o.I.basis)%8,strict=True)}


def residue(P):
    tab=lookup()
    rows=[tab[tuple(v)] for v in ints(8*P)%8]
    seen={(0,)*6}
    for x in rows:
        if x not in seen:
            seen={tuple((np.array(u)+k*np.array(x))%8) for u in seen for k in range(8)}
    return frozenset(seen)


def peel8(P):
    m,_,o,G,co,M,_,_=setup(0)
    S=sp.eye(28)
    cur=P
    steps=0
    while True:
        W=residue(cur)
        if all(all(v%2==0 for v in x) for x in W):
            z,Q,_=peel4(canon(cur,4))
            S=S*Q
            break
        if len(W)==8:
            x=min(v for v in W if any(z%2 for z in v))
            assert canon(cur)==canon(geo(x,8)[0])
            z,n,Q,_=descent(x)
            assert n==2
            S=S*Q
            break
        choices=[v for v in sorted(W) if any(v) and all(z%4==0 for z in v)
                 and all(v[j]==0 for j in (1,2,3,4))]
        assert choices
        b=sp.Matrix([[v//4 for v in choices[0]]])*o.I.basis
        assert (b*G*b.T)[0]==4
        Q=sp.eye(28)-G*b.T*b/2
        cur=canon(cur*Q)
        assert len(residue(cur))==len(W)//2
        S=S*Q
        steps+=1
    U=P*S*geo(z,2)[0].inv()
    assert all(v.is_Integer for v in U) and abs(U.det())==1
    K=co*sp.diag(m.element**3,sp.eye(6))*M
    assert S*o.A==o.A*S and S*K==K*S
    assert S*o.gram_l*S.T==o.gram_l and S*o.gram_r*S.T==o.gram_r
    return z,S,steps


def compare(prior):
    _,_,o,G,_,_,ib0,_=setup(0)
    AA,cos,ib,_=base_data()
    out=defaultdict(list)
    stat=Counter()
    for x,Y in groups8():
        for B,A,n,C in matrices(x,Y):
            P,R=fold(B,A,n,C,G)
            z,S,steps=peel8(P)
            mat=ints(96*sp.diag(S,S)*geo(z,2)[2]/6)
            hmat=np.hstack((ib,3*ib))@mat
            hh=(AA@ints(ib0*G*B.row(0).T)).ravel()
            assert np.all(hh%2==0)
            par=hh//2%4
            vals,ids,back,nn=np.unique(np.column_stack(((AA@hmat)%96,par)),axis=0,
                                      return_index=True,return_inverse=True,return_counts=True)
            assert np.array_equal(cos,cos[ids][back])
            rn=ints(R)
            count=Counter()
            for ii,w in zip(ids,nn,strict=True):
                a=AA[ii]
                h6=a@ib
                par=int(hh[ii]//2%4)
                kt0=(-par)%4
                ktc=list(product((kt0,kt0+4),*[range(2)]*len(Y)))
                ttc=list(product((par,par+4),*[range(2)]*len(Y)))
                for kt,tt in product(ktc,ttc):
                    u=np.r_[h6+6*np.array(tt)@rn,3*h6+6*np.array(kt)@rn]
                    key=(z,2,tuple(int(v) for v in u@mat%96))
                    rec=(x,Y,tuple(int(v) for v in C),tuple(int(v) for v in a),kt,tt,int(w))
                    if key in out:
                        old=out[key]
                        out[key]=(*old[:-1],old[-1]+int(w))
                    else:
                        out[key]=rec
                    count[key in prior]+=int(w)
            stat[len(Y),sum(z),len(vals)]+=1
            print('multi8',x,Y,tuple(C),'steps',steps,'target',z,'weights',count,flush=True)
    assert set(out)==prior and sum(v[-1] for v in out.values())==58392576
    print('multi8 stats',stat,'keys',len(out),'new',len(out.keys()-prior),
          'labels',sum(v[-1] for v in out.values()),flush=True)
    return out
