# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-three-families.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/vi_three
import vi, sys, time, pickle
from embs import EMBS
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
out={}
for name in (sys.argv[1:] or EMBS):
    t0=time.time()
    e=vi.Emb(EMBS[name]); conf=vi.conflicts(e); n=len(e.eff)
    A=np.array([[float(x) for x in mu] for k,mu,v in e.eff]).T
    b=-np.array([float(x) for x in e.Lc])
    M=1e4
    # vars: w (n), z (n)
    rows=[];lo=[];hi=[]
    Aeq=np.hstack([A,np.zeros_like(A)])
    cons=[LinearConstraint(Aeq,b,b)]
    W=np.hstack([np.eye(n),-M*np.eye(n)]); cons.append(LinearConstraint(W,-np.inf,0))
    pairs=[(a,c) for a in range(n) for c in conf[a] if a<c]
    if pairs:
        P=np.zeros((len(pairs),2*n))
        for i,(a,c) in enumerate(pairs): P[i,n+a]=1; P[i,n+c]=1
        cons.append(LinearConstraint(P,-np.inf,1))
    integ=np.r_[np.zeros(n),np.ones(n)]
    res=milp(np.r_[np.zeros(n),np.ones(n)],constraints=cons,integrality=integ,bounds=Bounds(np.zeros(2*n),np.r_[np.full(n,np.inf),np.ones(n)]))
    sup=None
    if res.status==0: sup=tuple(i for i in range(n) if res.x[n+i]>0.5 and res.x[i]>1e-9)
    out[name]=(res.status,sup,len(pairs))
    print(name,'eff',n,'conflict pairs',len(pairs),'MILP status',res.status,res.message[:40],'support size',None if sup is None else len(sup),round(time.time()-t0,1),flush=True)
pickle.dump(out,open(vi.os.path.dirname(vi.CACHE)+'/milp.pkl','wb'))
