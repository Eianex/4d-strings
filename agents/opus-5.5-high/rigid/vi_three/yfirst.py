# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-three-families.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/vi_three
import vi, sys, time, pickle, random
from embs import EMBS
from fractions import Fraction as F
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
name=sys.argv[1]
e=vi.Emb(EMBS[name]); D0=vi.os.path.dirname(vi.CACHE)
Y=pickle.load(open(f'{D0}/ys_{name}.pkl','rb')); K=Y['K']
cons=[[vi.ip(al,kv) for kv in K] for al in e.col+e.wk]
V=vi.nullspace(cons,len(K)); D=len(V)
Vvec=[[sum(v[k]*K[k][j] for k in range(len(K))) for j in range(22)] for v in V]  # 22-dim vectors
conf=vi.conflicts(e); n=len(e.eff)
rep=[next(iter(v)) for k,mu,v in e.eff]
Lv=vi.L()
def affine(R):
    # rows [coeffs(D), rhs]
    Rr,piv=vi.rref([list(r) for r in R],D+1)
    y0=[F(0)]*D
    for i,p in enumerate(piv): y0[p]=Rr[i][D]
    dirs=vi.nullspace([r[:D] for r in Rr],D)
    return y0,dirs
def vec(y): return [sum(y[i]*Vvec[i][j] for i in range(D)) for j in range(22)]
def milp_sup(idx):
    if not idx: return None
    A=np.array([[float(x) for x in e.eff[i][1]] for i in idx]).T; m=len(idx)
    b=-np.array([float(x) for x in e.Lc])
    cons_=[LinearConstraint(np.hstack([A,np.zeros_like(A)]),b,b),LinearConstraint(np.hstack([np.eye(m),-1e4*np.eye(m)]),-np.inf,0)]
    pos={i:a for a,i in enumerate(idx)}
    pairs=[(pos[a],pos[c]) for a in idx for c in conf[a] if c in pos and a<c]
    if pairs:
        P=np.zeros((len(pairs),2*m))
        for t,(a,c) in enumerate(pairs): P[t,m+a]=1; P[t,m+c]=1
        cons_.append(LinearConstraint(P,-np.inf,1))
    r=milp(np.r_[np.zeros(m),np.ones(m)],constraints=cons_,integrality=np.r_[np.zeros(m),np.ones(m)],bounds=Bounds(np.zeros(2*m),np.r_[np.full(m,np.inf),np.ones(m)]),options=dict(time_limit=60))
    if r.status!=0: return None
    return tuple(idx[a] for a in range(m) if r.x[m+a]>0.5 and r.x[a]>1e-9)
random.seed(0)
out=[]; seen=set()
for s,(nf,sign,R,net) in enumerate(Y['sols']):
    y0,dirs=affine(R)
    # impose L.Y = 0
    Ly0=vi.ip(Lv,vec(y0)); Ld=[vi.ip(Lv,vec(d)) for d in dirs]
    if all(x==0 for x in Ld):
        if Ly0!=0: print(s,'L.Y != 0 forced'); continue
        base,dd=y0,dirs
    else:
        j=next(i for i,x in enumerate(Ld) if x)
        base=[a-Ly0/Ld[j]*b for a,b in zip(y0,dirs[j])]
        dd=[[a-Ld[i]/Ld[j]*b for a,b in zip(dirs[i],dirs[j])] for i in range(len(dirs)) if i!=j]
    y=[a+sum(F(random.randint(-50,50),random.randint(1,30))*d[i] for d in dd) for i,a in enumerate(base)]
    Yv=vec(y)
    neutral=tuple(i for i in range(n) if vi.ip(rep[i],Yv)==0)
    key=neutral
    if key in seen: continue
    seen.add(key)
    sup=milp_sup(list(neutral))
    print(s,'affdim',len(dd),'neutral',len(neutral),'MILP',None if sup is None else len(sup),flush=True)
    out.append((s,y,base,dd,neutral,sup))
pickle.dump(out,open(f'{D0}/yfirst_{name}.pkl','wb'))
