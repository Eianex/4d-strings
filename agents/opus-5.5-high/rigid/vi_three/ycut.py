# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-three-families.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/vi_three
import vi, sys, time, pickle
from embs import EMBS
from ymilp import moment_rows
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
name=sys.argv[1]; maxit=int(sys.argv[2]); tl=int(sys.argv[3])
e=vi.Emb(EMBS[name]); n=len(e.eff); D=len(e.H)
rows,rhs,nf,sign=moment_rows(e)
conf=vi.conflicts(e)
M=1e3; Mw=1e4
A=[];lo=[];hi=[]
def add(row,l,h): A.append(row); lo.append(l); hi.append(h)
for r,b in zip(rows,rhs): add([float(x) for x in r]+[0]*(2*n),float(b),float(b))
for j in range(D): add([0]*D+[float(e.eff[i][1][j]) for i in range(n)]+[0]*n,-float(e.Lc[j]),-float(e.Lc[j]))
for i in range(n):
    mu=[float(x) for x in e.eff[i][1]]
    z=[0]*n; z[i]=M
    add(mu+[0]*n+z,-np.inf,M); add([-x for x in mu]+[0]*n+z,-np.inf,M)
    ww=[0]*n; ww[i]=1; zz=[0]*n; zz[i]=-Mw; add([0]*D+ww+zz,-np.inf,0)
for a in range(n):
    for c in conf[a]:
        if a<c:
            zz=[0]*n; zz[a]=1; zz[c]=1; add([0]*(D+n)+zz,-np.inf,1)
lb=np.r_[np.full(D,-50.0),np.zeros(n),np.zeros(n)]; ub=np.r_[np.full(D,50.0),np.full(n,np.inf),np.ones(n)]
cuts=[]; found=[]
log=[]
for it in range(maxit):
    t0=time.time()
    r=milp(np.r_[np.zeros(D+n),np.ones(n)],constraints=[LinearConstraint(np.array(A),lo,hi)],integrality=np.r_[np.zeros(D+n),np.ones(n)],bounds=Bounds(lb,ub),options=dict(time_limit=tl))
    if r.status!=0:
        print(it,'MILP status',r.status,r.message[:60],flush=True); log.append(('end',r.status)); break
    S=tuple(i for i in range(n) if r.x[D+n+i]>0.5 and r.x[D+i]>1e-9)
    sols,yst,K=vi.ysearch(e,S,20000)
    print(it,'S',len(S),'Y',len(sols),yst,round(time.time()-t0,1),flush=True)
    log.append((S,len(sols),yst))
    if sols:
        found.append((S,sols)); 
    zz=[0]*n
    for i in S: zz[i]=1
    add([0]*(D+n)+zz,-np.inf,len(S)-1)
    pickle.dump(dict(log=log,found=found),open(vi.os.path.dirname(vi.CACHE)+f'/ycut_{name}.pkl','wb'))
    if found and len(found)>=3: break
