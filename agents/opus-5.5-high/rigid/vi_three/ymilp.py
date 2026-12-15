# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-three-families.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/vi_three
"""Relaxed joint search: Y (first-moment conditions of the family search) + conflict-free FI support, Y-neutral."""
import vi, sys, time, pickle
from embs import EMBS
import survey as sv
from fractions import Fraction as F
from collections import Counter
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

def moment_rows(e):
    """rows (in t' coordinates c, Y = sum c_k H_k) and rhs: per shape s, sum_groups n (mu.c) = sign nf T1[s]."""
    st=vi.data()['states']
    P=Counter()
    for q in st:
        h=e.hw(q); P[(h,e.tc(q))]+=1
    S=Counter()
    for (h,mu),n in P.items():
        S[(h,mu)]+=n; S[(tuple(-x for x in h),vi.neg(mu))]-=n
    groups=Counter()
    for (h,mu),n in S.items():
        if n and min(h)>=0: groups[(h,mu)]+=n
    Z=Counter()
    for (h,mu),n in groups.items(): Z[h]+=n
    ZT=Counter(); T1=Counter()
    for (s,y),n in sv.TARGET.items(): ZT[s]+=n; T1[s]+=n*y
    q=Z.get((1,0,1),0); sign=1 if q>0 else -1; nf=abs(q)
    assert {k:v for k,v in Z.items() if v}=={k:sign*nf*v for k,v in ZT.items() if v}, 'shape counts'
    D=len(e.H)
    rows=[];rhs=[]
    for s in set(h for h,_ in groups)|set(T1):
        row=[F(0)]*D
        for (h,mu),n in groups.items():
            if h==s: row=[a+n*b for a,b in zip(row,mu)]
        rows.append(row); rhs.append(sign*nf*T1.get(s,0))
    return rows,rhs,nf,sign

def run(name,tl=300):
    e=vi.Emb(EMBS[name]); n=len(e.eff); D=len(e.H)
    rows,rhs,nf,sign=moment_rows(e)
    conf=vi.conflicts(e)
    # Y.mu in t' coords: Y = sum c_k H_k (22-dim), ip(q, Y) = sum c_k tc(q)_k -> mu.c
    # variables: c (D, free), w (n), z (n binary)
    M=1e3; Mw=1e4
    A=[];lo=[];hi=[]
    def add(row,l,h): A.append(row); lo.append(l); hi.append(h)
    for r,b in zip(rows,rhs): add([float(x) for x in r]+[0]*(2*n),float(b),float(b))
    for j in range(D):
        add([0]*D+[float(e.eff[i][1][j]) for i in range(n)]+[0]*n,-float(e.Lc[j]),-float(e.Lc[j]))
    for i in range(n):
        mu=[float(x) for x in e.eff[i][1]]
        z=[0]*n; z[i]=M
        add(mu+[0]*n+z,-np.inf,M)        # mu.c <= M(1-z)
        add([-x for x in mu]+[0]*n+z,-np.inf,M)
        ww=[0]*n; ww[i]=1; zz=[0]*n; zz[i]=-Mw
        add([0]*D+ww+zz,-np.inf,0)
    for a in range(n):
        for c in conf[a]:
            if a<c:
                zz=[0]*n; zz[a]=1; zz[c]=1; add([0]*(D+n)+zz,-np.inf,1)
    A=np.array(A)
    lb=np.r_[np.full(D,-50.0),np.zeros(n),np.zeros(n)]; ub=np.r_[np.full(D,50.0),np.full(n,np.inf),np.ones(n)]
    t0=time.time()
    r=milp(np.r_[np.zeros(D+n),np.ones(n)],constraints=[LinearConstraint(A,lo,hi)],integrality=np.r_[np.zeros(D+n),np.ones(n)],bounds=Bounds(lb,ub),options=dict(time_limit=tl))
    sup=None
    if r.x is not None: sup=tuple(i for i in range(n) if r.x[D+n+i]>0.5 and r.x[D+i]>1e-9)
    print(name,'moment rows',len(rows),'status',r.status,r.message[:50],'sup',sup,round(time.time()-t0,1),flush=True)
    return r.status,sup,(None if r.x is None else r.x[:D])
if __name__=='__main__':
    out={}
    for name in sys.argv[2:]: out[name]=run(name,int(sys.argv[1]))
    pickle.dump(out,open(vi.os.path.dirname(vi.CACHE)+'/ymilp_'+'_'.join(sys.argv[2:])+'.pkl','wb'))
