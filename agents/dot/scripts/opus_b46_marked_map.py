"""Constructive higher-order checks of the marked geometry theorem."""
from collections import Counter
from itertools import product
from math import gcd

import numpy as np
import sympy as sp
from opus_b46_affine_all import ZEDS
from opus_b46_even_equivalence import setup
from opus_b46_even_full_inventory import ints
from opus_b46_higher_geometry import phases, to6
from opus_b46_marked_geometry import _vecs_of_norm
from opus_b46_multi_even import base_data
from opus_b46_order8 import geo
from opus_b46_wilson_odd_even import _int_row_reduce
from sympy.matrices.normalforms import hermite_normal_form

from strings4d.leech import lll_gram


def marked_map(x,n):
    m,_,o,G,co,M,_,_=setup(0)
    P,_,_,lat,det=geo(x,n)
    ib=o.I.basis
    color=ib[[1,4],:]
    weak=6*sp.Matrix([[0,0,-1,0,0,0]])*o.I.Ginv*ib
    F=lat[1,0]
    _,U,r=_int_row_reduce((F*G*color.T).tolist())
    J=sp.Matrix(U[r:])*F
    assert J.rows==4
    B,_=lll_gram((J*G*J.T).tolist())
    J=sp.Matrix(B)*J
    H=J*G*J.T
    assert H.det()==det//12
    base=ib[[0,5,2,3],:]
    projector=G*ib.T*o.I.Ginv*ib
    K=co*sp.diag(m.element**3,sp.eye(6))*M
    for z in ZEDS:
        Q=geo(z,2)[0]
        if geo(z,2)[4]!=det:
            continue
        target=base
        if any(z):
            v=sp.Matrix([[z[i] for i in (0,5,2,3)]])
            B=hermite_normal_form((2*sp.eye(4)).col_join(v).T).T/2
            target=B*target
        tg=target*G*target.T
        w=weak*G*target.T*tg.inv()
        vs=[_vecs_of_norm(H,int(tg[i,i])) for i in range(4)]
        opts=[[sp.Matrix([v])*J for v in vv] for vv in vs]
        front=[[]]
        for i in range(4):
            front=[[*cc,v] for cc in front for v in opts[i]
                   if all((v*G*u.T)[0]==tg[i,j] for j,u in enumerate(cc))]
        target=target.col_join(color)
        gram=target*G*target.T
        for cc in front:
            W=sp.Matrix.vstack(*cc)
            if w*W!=weak:
                continue
            W=W.col_join(color)
            S=sp.eye(28)-projector+G*W.T*gram.inv()*target
            D=P*S*Q.inv()
            if all(v.is_Integer for v in D):
                assert abs(D.det())==1
                assert S*o.gram_l*S.T==o.gram_l and S*o.gram_r*S.T==o.gram_r
                assert S*o.A==o.A*S and S*K==K*S
                assert color*S==color and weak*S==weak
                return z,S
    raise AssertionError('no marked isometry')


def phase_sample(x,n,prior):
    _,_,o,G,_,_,ib0,_=setup(0)
    AA,cos,ib,_=base_data()
    z,S=marked_map(x,n)
    mat=sp.diag(S,S)*geo(z,2)[2]/6
    den=int(sp.ilcm(96,*[v.q for v in mat]))
    mm=ints(den*mat)
    B=sp.Matrix([x])*o.I.basis
    q=B*G
    i=next(i for i,v in enumerate(q) if gcd(int(v),n)==1)
    tau=pow(int(q[i]),-1,n)*np.eye(28,dtype=np.int64)[i]
    hh=(AA@ints(ib0*G*B.T)).ravel()
    a,b=gcd(6,n),gcd(2,n)
    assert np.all(hh%a==0) and np.all(hh%b==0)
    par=hh%n
    hmat=np.hstack((ib,3*ib))@mm
    vals,ids,back,nn=np.unique(np.column_stack(((AA@hmat)%den,par)),axis=0,
                              return_index=True,return_inverse=True,return_counts=True)
    assert np.array_equal(cos,cos[ids][back])
    keys=set()
    for ii in ids:
        h6=AA[ii]@ib
        na,nb=n//a,n//b
        tt0=(-pow(6//a,-1,na)*int(par[ii]//a))%na
        kt0=(-pow(2//b,-1,nb)*int(par[ii]//b))%nb
        for kt,tt in product([kt0+i*nb for i in range(b)],[tt0+i*na for i in range(a)]):
            assert (hh[ii]+6*tt)%n==0 and (hh[ii]+2*kt)%n==0
            u=np.r_[h6+6*tt*tau,3*h6+6*kt*tau]
            ph=u@mm%den
            assert np.all(96*ph%den==0)
            keys.add((z,2,tuple(int(v) for v in 96*ph//den)))
    assert keys <= prior
    print('higher sample',n,x,'target',z,'affine keys',len(keys),'all old',flush=True)
    return len(keys)


def samples(prior):
    counts=Counter()
    for n in (16,32):
        by={0:[],1:[]}
        for x,_y,k in phases(n):
            by[k%2].append((k,to6(x)))
        for cat in by.values():
            for k,x in sorted(cat,reverse=True)[:3]:
                counts[n,k%2]+=phase_sample(x,n,prior)
    assert counts=={(16,0):192,(16,1):192,(32,0):192,(32,1):192}
    print('higher sample key counts',counts,flush=True)
    for n in (9,27):
        assert not list(phases(n))  # pure-I mod-9 obstruction
    print('no primitive fixed lines of order 9 or 27',flush=True)
