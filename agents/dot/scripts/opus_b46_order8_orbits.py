"""Symmetry reduction and trace tests for new order-eight affine classes."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache

import numpy as np
import sympy as sp
from opus_b46_even_equivalence import setup
from opus_b46_even_full_inventory import ints
from opus_b46_multi_even import symmetries
from opus_b46_order4_spectra import engines4 as _engines4
from opus_b46_order8 import descent, geo


def orbits(data,prior):
    _,_,o,G,_,_,ib0,_=setup(0)
    ib=ints(ib0)
    maps=[]
    for R,U,cmap in symmetries():
        q=tuple(int(v) for v in sp.Matrix([[0,0,-1,0,0,0]])*U)
        if cmap[1]!=1 or q not in ((0,0,-1,0,0,0),(0,0,1,0,0,0)):
            continue
        maps.append((R,o.I.basis*R*G*o.I.basis.T*o.I.Ginv))
    @cache
    def map_geo(x,i):
        z,n,S,_=descent(x)
        R,U=maps[i]
        y=tuple(int(v)%n for v in sp.Matrix([z])*U)
        if n>2:
            y=min(y,tuple((-v)%n for v in y))
        M=ints(96*sp.diag(S*R,S*R)*geo(y,n)[2]/6)
        return y,n,M
    # All order-eight lattices reduce to order-two geometries.
    todo={k for k in data if k[1]==2 and (k[0],k[2],1) not in prior}
    adj=defaultdict(set)
    for k0 in todo:
        x,a,kt,tt,ns,w=data[k0][0]
        h6=np.array(a)@ib
        tau=ints(geo(x,8)[1]).ravel()
        u=np.r_[h6+6*tt*tau,3*h6+6*kt*tau]
        for i in range(len(maps)):
            y,n,M=map_geo(x,i)
            k1=(y,n,tuple(int(v) for v in u@M%96))
            if k1 in todo:
                adj[k0].add(k1)
                adj[k1].add(k0)
    out=[]
    while todo:
        k=next(iter(todo))
        comp={k}
        stack=[k]
        while stack:
            for k1 in adj[stack.pop()]:
                if k1 not in comp:
                    comp.add(k1)
                    stack.append(k1)
        todo-=comp
        reps=sorted(v for k in comp for v in data[k])
        assert len({v[4] for v in reps})==1
        out.append((len(comp),reps[0],sum(v[-1] for v in reps)))
    out.sort(key=lambda t:t[1])
    assert len(out)==6 and all(v[0]==24 for v in out)
    print('new even classes',len(out),Counter(v[0] for v in out),flush=True)
    for v in out:
        print(v,flush=True)
    return out




def engines8(*args):
    # The order-four routines use the exact same affine generators and
    # projection algorithms; only replace their folding geometry.
    import opus_b46_order4_spectra as s4
    old=s4.geometry
    try:
        s4.geometry=lambda x:geo(x,8)
        return _engines4(*args)
    finally:
        s4.geometry=old


def spectra(reps):
    import opus_b46_order4_spectra as s4
    old=s4.engines4
    s4.engines4=engines8
    try:
        for i,(_n,r,_w) in enumerate(reps):
            x,a,kt,tt,ns,_=r
            print('representative',r[:5],flush=True)
            idx=s4.theta2(x,a,kt,tt)
            assert idx is not None
            u=(F(1,12),0,-F(5,12),F(5,6),0,-F(5,12))
            v=tuple(-t for t in u)
            expect={0:{('3b',1,u):3},1:{('3b',1,u):-3},4:{('3b',1,v):-3},5:{('3b',1,v):3}}
            assert idx==expect.get(i,{})
            if ns[1]>=2 or (ns[1] and any(v>0 for v in idx.values())):
                out=s4.full(x,a,kt,tt)
                valid,counts=s4.restricted_norms(x,a,kt,tt)
                assert len(out)==2
                for T,anti,_col,diff,neutral in out:
                    assert neutral==6 and len(anti)<=1
                    if diff:
                        assert len(anti)==1 and set(anti.values())=={3}
                        assert T==tuple(-36*v for v in next(iter(anti)))
                    else:
                        assert T==(0,)*6 and not anti
                assert sorted(round(abs(c),8) for c in valid)==[0.33333333,0.33333333,1.,1.]
                assert all(len(anti)<=1 for anti in counts)
                print('critical' ,'full',[(x[0],x[1]) for x in out],
                      'order6 only',[abs(c) for c in valid],counts,flush=True)
    finally:
        s4.engines4=old
