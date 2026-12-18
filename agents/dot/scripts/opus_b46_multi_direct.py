"""Direct rank-two/three massless trace equality with the peeled single model."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

import numpy as np
import opus_b46_even_project as ep
import sympy as sp
from opus_b46_even_equivalence import setup
from opus_b46_even_exact_seed import certify
from opus_b46_even_full_inventory import all_labels, ints
from opus_b46_even_representatives import normchoices, projected
from opus_b46_multi_even import geometry
from opus_b46_multi_reduce import canonical, peel, peeled, peeled_single, phase_map
from opus_b46_wilson_odd_even import a21, fa, lift_certificate

from strings4d import front_b25 as b25
from strings4d import front_b33 as b

X2=((0,0,0,0,0,1),(0,0,0,1,0,0))
X3=(*X2,(1,0,0,0,0,0))
SAMPLES=(
    (X2,(1,1,1,1),(0,0,1,0,0,4),(0,0),(0,0)),
    (X3,(1,0,0,0,1,1,1,1,1),(0,0,1,0,0,2),(1,0,1),(0,0,0)),
)


def multi_engines(X,cf,a,kt,tt):
    m,_,o,G,co,M,ib0,g1=setup(0)
    old=b25.orbifold(m,a,"Z6-II")
    assert old.I.basis==o.I.basis
    P,R,res,lat,det=geometry(X,cf)
    pi=P.inv()
    h=sp.Matrix([old.h])
    dt=h+sp.Matrix([tt])*R
    dk=3*h+sp.Matrix([kt])*R
    es=[]
    for j,e in b.GENERATORS:
        rot=co*sp.diag(m.element**(j+3*e),m.theta**j)*M
        pr=sum((rot**z for z in range(6)),sp.zeros(28))/6
        hs=(j*dt+e*dk)*pr
        mixed=bool((hs*old.gram_r*hs.T)[0])
        es.append(fa.Orbifold(6,P*old.gram_l*P.T,P*old.gram_r*P.T,P*rot*pi,
                             [F(0)]*28 if mixed else list(hs*pi),
                             [F((j+3*e)*v%1) for v in fa.LEECH_LEFT_ANGLES],
                             [F(j*v%1) for v in fa.Z6II_ANGLES],
                             [j*v for v in fa.Z6II_V]))
        if mixed:
            assert hs*rot==hs
            es[-1].h=[F(v) for v in hs*pi]
    T,K=es[0].A,es[1].A*es[0].A.inv()
    dt,dk=dt*pi,dk*pi
    assert T*K==K*T and K**2==sp.eye(28)
    assert all(v.is_Integer for v in sum((dt*T**j for j in range(6)),sp.zeros(1,28)))
    assert all(v.is_Integer for v in dk+dk*K)
    assert all(v.is_Integer for v in dt*(K-sp.eye(28))-dk*(T-sp.eye(28)))
    es[0]._dot_hfull=dt
    return es,old,P,dk-3*dt


def spectra(es,old,P,tau,S,exact_seed=False):
    lift_certificate(es[0].A,es[1].A*es[0].A.inv(),es[0].gram_l-es[0].gram_r)
    assert max(e.closure_defect() for e in es)<1e-9
    if exact_seed:
        for a in (1,3):
            certify(es,tau,a)
    ts=ep.traces(es,tau)
    norm=[normchoices(ts,g) for g in (1,2)]
    ab=es[0].I.basis*P
    cf=old.I.basis*ab.T*(ab*ab.T).inv()
    assert cf*ab==old.I.basis
    G=old.gram_l-old.gram_r
    U=old.I.basis*S*G*old.I.basis.T*old.I.Ginv
    assert U*old.I.basis==old.I.basis*S
    mat=U.inv()*cf
    st_all=[]
    for a,c in product(*norm):
        if any(projected(ts,(1,a,c),ch)[1] for ch in product(range(6),range(2))):
            continue
        st,_=projected(ts,(1,a,c))
        out={}
        chiral=Counter()
        for g,ss in st.items():
            assert {(tuple(-x for x in q),tuple(-x for x in r),pl):n
                    for (q,r,pl),n in ss.items()}==st[b._neg(g)]
            for (q,r,pl),n in ss.items():
                v=tuple(F(z) for z in mat*sp.Matrix(q))
                out[g,v,r,pl]=n
                if r[0]==-F(1,2):
                    chiral[v]+=n
        t=tuple(sum(n*q[j] for q,n in chiral.items()) for j in range(6))
        gram=sp.Matrix(old.I.G)
        for i,j,k in product(range(6),repeat=3):
            cu=sum(n*q[i]*q[j]*q[k] for q,n in chiral.items())
            assert cu==(t[i]*gram[j,k]+t[j]*gram[i,k]+t[k]*gram[i,j])/12
        st_all.append(out)
        print('projected spectrum',sum(out.values()),'Tr',t,flush=True)
    assert len(st_all)==2
    return st_all


def check(sample,old_keys):
    X,cf,a,tk,tt=sample
    _,_,o,G,_,_,ib0,_=setup(0)
    _,R,_,_,_=geometry(X,cf)
    x,S,_=peeled(X,cf)
    h6=np.array(a)@ints(ib0)
    rn=ints(R)
    u=np.r_[h6+6*np.array(tt)@rn,3*h6+6*np.array(tk)@rn]
    key=(x,tuple(int(v) for v in u@phase_map(x,tuple(S))%24),1)
    nc,a1,col,x1,kt1,tt1,n=old_keys[key]
    p1=a21.wilson_basis(G,sp.Matrix([x1])*o.I.basis/2,2)
    y,S1,_=peel(canonical(p1))
    assert y==x
    print('sample',sample,'single label',old_keys[key],flush=True)
    sm=spectra(*multi_engines(*sample),S,True)
    ss=spectra(*ep.engines(0,nc,x1,kt1,tt1,a1),S1)
    assert all(any(v==w for w in ss) for v in sm)
    assert all(any(v==w for w in sm) for v in ss)
    print('exact equality of both full massless spectra',len(X),flush=True)


if __name__=='__main__':
    ep.setup=setup
    old_keys=peeled_single(all_labels(True))
    for sample in SAMPLES:
        check(sample,old_keys)
