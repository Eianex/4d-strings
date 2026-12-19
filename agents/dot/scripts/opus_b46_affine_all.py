"""Finite affine cohomology for the reduced B46 Narain geometries.

This is an upper envelope on shifts, not a proof all of them arise from Wilson lines.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import product

import numpy as np
import sympy as sp
from opus_b46_even_equivalence import setup
from opus_b46_even_full_inventory import ints
from opus_b46_multi_even import symmetries
from opus_b46_order8 import geo
from opus_b46_wilson_odd_even import _int_row_reduce, b46, fixed
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

# isort: split
from strings4d.niemeier_completion import massless_untwisted_roots

ZEDS=((0,0,0,0,0,0),(1,0,0,1,0,1),(1,0,0,1,0,0),(0,0,0,1,0,1))


@cache
def frame(z):
    m,_,o,G,co,M,_,_=setup(0)
    P=geo(z,2)[0]
    pi=P.inv()
    T=P*o.A*pi
    K=P*co*sp.diag(m.element**3,sp.eye(6))*M*pi
    return P,T,K,P*G*P.T


def relations(z):
    P,T,K,gram=frame(z)
    eye=sp.eye(28)
    zero=sp.zeros(28)
    mm=(eye-T).row_join(eye-K)
    _,U,r=_int_row_reduce(mm.T.tolist())
    U=sp.Matrix(U)
    N=U[r:,:].T
    R=U.T.inv()[r:,:]
    assert R*N==sp.eye(N.cols) and N.cols==34
    L=(sum((T**j for j in range(6)),zero).col_join(zero)).row_join(
        zero.col_join(eye+K)).row_join((K-eye).col_join(eye-T))
    C=R*L
    assert N*C==L and all(v.is_Integer for v in C)
    C=sp.Matrix([[int(v) for v in row] for row in C.tolist()])
    H=hermite_normal_form(C)
    S=smith_normal_form(C,domain=sp.ZZ)
    fac=Counter(abs(int(S[i,i])) for i in range(S.rows))
    print('H1',z,fac,H.det(),flush=True)
    assert H.rows==H.cols==34
    return N,R,L,H


@cache
def cyclic_map(z):
    P,T,K,gram=frame(z)
    zero=sp.zeros(28)
    cols=[]
    for j,e in product(range(6),range(2)):
        if j or e:
            F=fixed(T**j*K**e)
            dp=gram*F.T
            cols.append((sum((T**i for i in range(j)),zero)*dp).col_join(e*T**j*dp))
    return ints(sp.Matrix.hstack(*cols))


def root_filter(z,arr):
    m,_,o,G,co,M,_,_=setup(0)
    P,T,K,gram=frame(z)
    roots=[]
    for al,d in massless_untwisted_roots(m):
        p=sp.Matrix([list(al)+[0]*6])*M
        ch=tuple(p*G*o.I.basis.T)
        if d==6 and any(ch) and (all(ch[i]==0 for i in (0,2,3,5)) or
                                 ch in ((0,0,-1,0,0,0),(0,0,1,0,0,0))):
            roots.append(p)
    assert len(roots)==48
    cols=[]
    for p in roots:
        v=p*P.inv()
        assert all(t.is_Integer for t in v)
        v=gram*v.T
        cols.append((3*v).col_join(v))
    return np.all(arr@ints(sp.Matrix.hstack(*cols))%6==0,axis=1)


def theta_filter(z,arr):
    _,_,o,G,_,_,_,_=setup(0)
    P,T,K,gram=frame(z)
    F=fixed(T)
    gi=(F*gram*F.T).inv()
    den=int(sp.ilcm(*[v.q for v in gi]))
    q=arr[:,:28]@ints(gram*F.T)
    qq=q.astype(object)
    norm=np.asarray((qq@ints(den*gi).astype(object)*qq).sum(axis=1),dtype=object)
    ok=3*norm%(36*den)==0
    c=o.I.basis[[1,4],:]*P.inv()
    assert all(v.is_Integer for v in c)
    col=arr[:,:28]@ints(gram*c.T)%6
    return ok&np.any(2*col%6!=0,axis=1)


def fixed_pairs(z):
    P,T,K,gram=frame(z)
    N,R,L,H=relations(z)
    eye=sp.eye(28)
    ker=np.array(b46.nullspace_mod((T-eye).row_join(K-eye).T.tolist(),2),dtype=np.int64)
    F=fixed(T)
    bs=np.array(list(product(range(2),repeat=len(ker))))@ker%2
    cs=np.array(list(product(range(3),repeat=6)))@ints(F)%3
    Nb=ints(N)
    def reps(vec):
        _,ii=np.unique(vec@Nb%6,axis=0,return_index=True)
        return vec[ii]
    aa=reps(np.hstack((3*bs,9*bs))%6)
    bb=reps(np.hstack((np.zeros_like(3*bs),3*bs)))
    cc=reps(np.hstack((2*cs,6*cs))%6)
    # The invariant 3-primary shifts already span the full 3-primary
    # part of H^1. Independently test the common mod-3 kernel, which
    # can also contain nonfixed rational directions.
    ker3=np.array(b46.nullspace_mod((T-eye).row_join(K-eye).T.tolist(),3),dtype=np.int64)
    cg=np.array(list(product(range(3),repeat=len(ker3))))@ker3%3
    full3=reps(np.hstack((2*cg,6*cg))%6)
    assert len(cc)==27 and {tuple(v) for v in full3@Nb%6}=={tuple(v) for v in cc@Nb%6}
    print('fixed torus mod3 dimension',len(ker3),'full cohomology image',len(full3),flush=True)
    dd=reps(np.array([(a+b)%6 for a,b in product(aa,bb)]))
    arr=reps(np.array([(a+b)%6 for a,b in product(dd,cc)]))
    assert np.all(arr@ints(L)%6==0)
    for g in (T,K):
        assert np.all(arr[:,:28]@ints(g-eye)%6==0)
        assert np.all(arr[:,28:]@ints(g-eye)%6==0)
    assert np.all(2*(arr[:,28:]-3*arr[:,:28])%6==0)
    phase=arr@cyclic_map(z)%6*16
    assert len({tuple(v) for v in phase})==len(arr)
    th=theta_filter(z,arr)
    rt=root_filter(z,arr)
    keep=th&rt
    print('fixed pairs',z,'all',len(arr),'theta',sum(th),'roots and theta',sum(keep),flush=True)
    return {(z,2,tuple(int(v) for v in ph)):tuple(int(v) for v in d)
            for ph,d in zip(phase[keep],arr[keep],strict=True)}


def all_pairs():
    out={}
    for z in ZEDS:
        out.update(fixed_pairs(z))
    assert len(out)==640
    return out


def even_oscillator_certificate():
    """The unshifted even-order T^n phase is one, with exact theta phases."""
    from fractions import Fraction as Fr
    from math import gcd, lcm

    # isort: split
    from strings4d import front_a3 as fa
    for z in ZEDS:
        P,T,K,gram=frame(z)
        for j,e in product(range(6),range(2)):
            if not (j or e):
                continue
            n=lcm(6//gcd(6,j),2//gcd(2,e))
            rot=T**j*K**e
            B=fixed(rot)
            gi=(B*gram*B.T).inv()
            assert all((n*gi[i,k]/(2 if i==k else 1)).is_Integer
                       for i in range(gi.rows) for k in range(gi.cols))
            if n%2:
                continue
            pl=[Fr((j+3*e)*v%1) for v in fa.LEECH_LEFT_ANGLES if ((j+3*e)*v)%1]
            pr=[Fr(j*v%1) for v in fa.Z6II_ANGLES if (j*v)%1]
            etaL=len(pl)-(22-2*len(pl))
            etaR=len(pr)-(6-2*len(pr))-4
            base=[]
            for side,angles,sgn in (('L',pl,1),('R',pr,-1)):
                for v in angles:
                    a,b,_=fa._canon_theta(Fr(1,2),Fr(1,2)+sgn*v,True)
                    base.append((side,'B',0,a,b))
            for al,be in product((Fr(0),Fr(1,2)),repeat=2):
                facs=base.copy()
                for i,v in enumerate(fa.Z6II_V):
                    a,b,_=fa._canon_theta(al,be-j*v,False)
                    facs.append(('R','F',i,a,b))
                fs=tuple(fa._factor_S(f)[0] for f in facs)
                fs=tuple(sorted(f for f in fs if f[1]=='B'))+tuple(f for f in fs if f[1]=='F')
                orig=fs
                ph=Fr(0)
                for _ in range(n):
                    nxt=[]
                    for f in fs:
                        a,b=fa._factor_T(f)
                        nxt.append(a)
                        ph+=b
                    ph+=Fr(etaL-etaR,24)
                    fs=tuple(sorted(f for f in nxt if f[1]=='B'))+tuple(f for f in nxt if f[1]=='F')
                assert fs==orig and ph%1==0,(z,j,e,ph)
    print('four geometries: exact spin and even-order oscillator phases',flush=True)


def level_filter(data):
    """Necessary cyclic level matching relative to the zero-shift geometry."""
    from math import gcd, lcm
    out={}
    hist=Counter()
    for z in ZEDS:
        P,T,K,gram=frame(z)
        keys=[k for k in data if k[0]==z]
        ds=np.array([data[k] for k in keys],dtype=np.int64)
        bad=np.zeros((len(keys),11),dtype=bool)
        col=0
        for j,e in product(range(6),range(2)):
            if not (j or e):
                continue
            n=lcm(6//gcd(6,j),2//gcd(2,e))
            F=fixed(T**j*K**e)
            if not F.rows:
                col+=1
                continue
            dp=gram*F.T
            q=ds@ints((j*dp).col_join(e*dp))
            gi=(F*gram*F.T).inv()
            den=int(sp.ilcm(*[v.q for v in gi]))
            qq=q.astype(object)
            norm=(qq@ints(den*gi).astype(object)*qq).sum(axis=1)
            rem=n*norm%(72*den)
            assert np.all((rem==0)|(rem==36*den))
            bad[:,col]=rem!=0
            if n%2:
                assert not np.any(bad[:,col])
            col+=1
        ok=~np.any(bad,axis=1)
        for k,r,st in zip(keys,ds,ok,strict=True):
            if st:
                out[k]=tuple(int(v) for v in r)
        hist.update(Counter(tuple(np.where(v)[0]) for v in bad))
        print('all cyclic level cut',z,len(keys),sum(ok),flush=True)
    print('level mismatch pattern',hist,flush=True)
    return out


def reduce_pairs(data,prior):
    _,_,o,G,_,_,_,_=setup(0)
    maps=[]
    for R,U,cmap in symmetries():
        q=tuple(int(v) for v in sp.Matrix([[0,0,-1,0,0,0]])*U)
        if cmap[1]!=1 or q not in ((0,0,-1,0,0,0),(0,0,1,0,0,0)):
            continue
        maps.append((R,o.I.basis*R*G*o.I.basis.T*o.I.Ginv))
    @cache
    def map_geo(z,i):
        R,U=maps[i]
        y=tuple(int(v)%2 for v in sp.Matrix([z])*U)
        P=geo(z,2)[0]
        mat=ints(96*sp.diag(P*R,P*R)*geo(y,2)[2]/6)
        return y,mat
    todo=set(data)-prior
    adj=defaultdict(set)
    for k in todo:
        z=k[0]
        d=np.array(data[k])
        for i in range(len(maps)):
            y,mat=map_geo(z,i)
            t=(y,2,tuple(int(v) for v in d@mat%96))
            if t in todo:
                adj[k].add(t)
                adj[t].add(k)
    out=[]
    while todo:
        k=next(iter(todo))
        comp={k}
        stack=[k]
        while stack:
            for t in adj[stack.pop()]:
                if t not in comp:
                    comp.add(t)
                    stack.append(t)
        todo-=comp
        r=min(comp)
        out.append((len(comp),r[0],data[r]))
    out.sort()
    print('remaining affine classes',len(out),Counter(v[0] for v in out),flush=True)
    return out
