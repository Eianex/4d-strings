# ruff: noqa
import os,sys,itertools
import numpy as np
from collections import Counter
from generic_count_lib import Model,hnf
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form
X=os.environ['X']
for p in (X+'/L.pkl',os.environ['M1L']):
    m=Model(p); base=hnf([*m.x[m.one].tolist(),m.t.tolist(),*m.mods])
    def co(v):
        v=[int(z) for z in v]; o=[]
        for c,r in base:
            f,z=divmod(v[c],r[c]); assert not z
            o.append(f); v=[a-f*b for a,b in zip(v,r)]
        return o
    R=Matrix([co(v) for v in m.mods]); D=smith_normal_form(R,domain=ZZ)
    print(m.d['key'],'rank',len(base),'invariant factors',Counter(abs(D[i,i]) for i in range(min(D.shape))),'free',len(base)-R.rank())
    # the class: character that vanishes on free part? find characters of order 3 (rational charges allowed) : torsion elements
    # torsion generator class of field = homomorphism to Z3 vanishing on pure gauge combos is not canonical; test W in 3*group + ... 
    q=3
    from generic_count_sets import null
    ker=null(np.array([co(v) for v in m.mods])%q,q); print(' characters mod 3',len(ker),'values on W',(np.array(co(m.t))@ker.T%q).tolist())
    # R characters equivalent modulo gauge charges? gauge charges mod 3 of the lattice
    g=hnf(m.gauge[m.one].tolist()); 
    def cg(v):
        v=[int(z) for z in v]; o=[]
        for c,r in g:
            f,z=divmod(v[c],r[c]); assert not z
            o.append(f); v=[a-f*b for a,b in zip(v,r)]
        return o
    G=np.array([cg(v) for v in m.gauge[m.one]])%q
    K=np.array([co(v) for v in m.x[m.one]])@ker.T%q
    def rk(a):
        a=a.copy()%q;r=0
        for c in range(a.shape[1]):
            i=next((i for i in range(r,len(a)) if a[i,c]),None)
            if i is None: continue
            a[[r,i]]=a[[i,r]]; a[r]=a[r]*pow(int(a[r,c]),-1,q)%q
            for z in range(len(a)):
                if z!=r and a[z,c]: a[z]=(a[z]-a[z,c]*a[r])%q
            r+=1
        return r
    print(' rank of gauge charges mod 3',rk(G),'of all',rk(np.c_[G,K]))
