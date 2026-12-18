"""Direct mixed Z2/Z3 fold check: order 3/6 traces and noncyclic orbit one."""
import copy
from collections import defaultdict
from fractions import Fraction as F
from itertools import product

import numpy as np
import sympy as sp
from opus_b46_even_equivalence import setup, tau_for
from opus_b46_even_exact_seed import certify
from opus_b46_even_project import allowed, engines, seed
from opus_b46_wilson_odd_even import a21, fa, fixed

from strings4d import front_b33 as b

X=(0,0,0,1,0,1)
B=(0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,0,0,0,0)


def combined():
    m,_,old,G,co,M,_,_=setup(0)
    P=a21.wilson_basis(G,sp.Matrix([X])*old.I.basis/2,2)
    A=-2*sp.Matrix([B])/3*P.inv()
    assert all(v.is_Integer for v in 3*A)
    Q=a21.wilson_basis(P*G*P.T,A,3)
    pc=Q*P
    pi=pc.inv()
    h=sp.Matrix([old.h])
    # Quantum character of order two must be trivial on the 3-cosets;
    # 3 times the old representative has this property.
    dk=3*h+3*tau_for(0,X)
    dt=h
    es=[]
    for j,e in b.GENERATORS:
        rot=co*sp.diag(m.element**(j+3*e),m.theta**j)*M
        pr=sum((rot**z for z in range(6)),sp.zeros(28))/6
        hs=(j*dt+e*dk)*pr
        mixed=bool((hs*old.gram_r*hs.T)[0])
        es.append(fa.Orbifold(6,pc*old.gram_l*pc.T,pc*old.gram_r*pc.T,pc*rot*pi,
                             [F(0)]*28 if mixed else list(hs*pi),
                             [F((j+3*e)*v%1) for v in fa.LEECH_LEFT_ANGLES],
                             [F(j*v%1) for v in fa.Z6II_ANGLES],
                             [j*v for v in fa.Z6II_V]))
        if mixed:
            es[-1].h=[F(v) for v in hs*pi]
    es[0]._dot_hfull=dt*pi
    tau=(dk-3*dt)*pi
    # Compare exact fixed lattices and projections in the old frame.
    K=co*sp.diag(m.element**3,sp.eye(6))*M
    for j,e in product(range(6),range(2)):
        if not (j or e):
            continue
        rot=old.A**j*K**e
        L=fixed(P*rot*P.inv())*P
        Lc=fixed(pc*rot*pi)*pc
        if j in (1,2,4,5):
            assert a21._hnf_rows((6*L).applyfunc(int))==a21._hnf_rows((6*Lc).applyfunc(int))
        else:
            ib=old.I.basis
            a=L*G*ib.T*old.I.Ginv
            c=Lc*G*ib.T*old.I.Ginv
            assert a21._hnf_rows((72*a).applyfunc(int))==a21._hnf_rows((72*c).applyfunc(int))
    return es,old,pc,tau


def table(es,old,P,tau):
    assert max(e.closure_defect() for e in es)<1e-9
    certify(es,tau,1)
    r=b._orbit(((1,0),(0,1)),seed(es,tau,1))
    assert r['closure']<1e-9 and len(r['Z'])==48
    for (g,h),z in r['Z'].items():
        for lv in z.values():
            assert np.all(allowed(es[0],es,tau,g,lv.lat,lv.D,lv.MU)),(g,h)
    maps=[]
    for e in es:
        ib=e.I.basis*P
        cf=old.I.basis*ib.T*(ib*ib.T).inv()
        assert cf*ib==old.I.basis
        maps.append([[F(v) for v in row] for row in cf.tolist()])
    out={}
    for g,h in product(b.ELEMENTS,repeat=2):
        if g[0] not in (1,2,4,5):
            continue
        src=b.cyclic_source(g,h)
        if src is None:
            e=copy.copy(es[0])
            e._z={(0,0):r['Z'][g,h]}
            raw=e.expand(0,0)
            mp=maps[0]
            grp=1
        else:
            i,j,k=src
            raw=es[i].expand(j,k)
            mp=maps[i]
            grp=0
        tr=defaultdict(complex)
        for (q,pl,r0),c in raw.items():
            v=tuple(sum(a*b for a,b in zip(row,q,strict=True)) for row in mp)
            tr[v,r0,pl]+=c
        out[g,h]=dict(tr),grp
    return out


if __name__=='__main__':
    import opus_b46_even_project as ep
    ep.setup=setup
    a=table(*engines(0,0,X,1,0))
    c=table(*combined())
    assert a.keys()==c.keys()
    phase=None
    for k,(tr,g) in a.items():
        rr,r=c[k]
        assert g==r
        if g and phase is None and tr:
            key=next(iter(tr))
            assert abs(tr[key])>1e-9
            phase=rr[key]/tr[key]
            assert abs(abs(phase)-1)<1e-8
        ph=phase if g else 1
        if tr or rr:
            assert ph is not None
            assert all(abs(rr.get(key,0)-ph*tr.get(key,0))<1e-6 for key in tr.keys()|rr.keys())
    print('mixed witness: all 96 order3/6 spatial traces identical up to seed phase',
          phase,flush=True)
