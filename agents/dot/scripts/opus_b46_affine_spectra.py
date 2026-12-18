"""Trace and moment tests for the finite upper envelope of affine B46 pairs."""
from collections import Counter
from fractions import Fraction as F

import numpy as np
import sympy as sp
from opus_b46_affine_all import frame
from opus_b46_even_equivalence import setup
from opus_b46_even_full_inventory import ints
from opus_b46_order8 import family_shells8, geo

from strings4d import front_a3 as fa
from strings4d import front_b25 as b25
from strings4d import front_b33 as b


def chiral(z,d):
    m,shifts,o,G,co,M,ib0,g1=setup(0)
    P,T,K,gram=frame(z)
    dt=sp.Matrix([d[:28]])/6
    q=2*dt*P*G*o.I.basis.T
    nc=next(i for i,(_,a0) in enumerate(shifts)
            if all(v.is_Integer for v in q-sp.Matrix([a0])*ib0*G*o.I.basis.T/3))
    return nc


def windows(z,d):
    _,_,o,G,_,_,_,_=setup(0)
    P=frame(z)[0]
    dt=sp.Matrix([d[:28]])*P/6
    dk=sp.Matrix([d[28:]])*P/6
    nc=chiral(z,d)
    ns=[]
    for e in (0,1):
        q=family_shells8()[nc][e]
        D=G*geo(z,2)[3][2,e].T
        Q=o.I.Ginv*o.I.basis*D/12
        h=(2*dt+e*dk)*D
        den=int(sp.ilcm(*[v.q for v in list(Q)+list(h)]))
        ss=q[np.all((q@ints(den*Q)-ints(den*h).ravel())%den==0,axis=1)]
        sl=Counter(tuple(row[j] for j in (0,2,3,5)) for row in ss)
        assert all(v==3 for v in sl.values())
        ns.append(len(sl))
    return tuple(ns)


def engines(z,d,*unused):
    m,shifts,o,G,co,M,_,_=setup(0)
    P,T,K,gram=frame(z)
    nc=chiral(z,d)
    old=b25.orbifold(m,shifts[nc][1],"Z6-II")
    dt=sp.Matrix([d[:28]])/6
    dk=sp.Matrix([d[28:]])/6
    out=[]
    for j,e in b.GENERATORS:
        rot=T**j*K**e
        pr=sum((rot**z for z in range(6)),sp.zeros(28))/6
        hs=(j*dt+e*dk)*pr
        gl=P*old.gram_l*P.T
        gr=P*old.gram_r*P.T
        mixed=bool((hs*gr*hs.T)[0])
        out.append(fa.Orbifold(6,gl,gr,rot,[F(0)]*28 if mixed else list(hs),
                               [F((j+3*e)*v%1) for v in fa.LEECH_LEFT_ANGLES],
                               [F(j*v%1) for v in fa.Z6II_ANGLES],
                               [j*v for v in fa.Z6II_V]))
        if mixed:
            assert hs*rot==hs
            out[-1].h=[F(v) for v in hs]
    out[0]._dot_hfull=dt
    return out,old,P,dk-3*dt,nc


def verify_discarded(classes):
    """Independent numerical control of the ten exact level failures."""
    for _n,z,d in classes:
        es,*_=engines(z,d)
        defect=max(e.closure_defect() for e in es)
        assert defect>1
        print('level-veto class',z,windows(z,d),'closure defect',defect,flush=True)
