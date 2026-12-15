# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-three-families.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/vi_three
import vi, vif, sys, time, pickle
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from fractions import Fraction as F
from spin1 import SP1
name=sys.argv[1]; maxit=int(sys.argv[2])
e=vif.EmbF(SP1[name]); eff=e.eff; n=len(eff)
conf=vif.conflicts(e)
class Shim: pass
s=Shim(); s.H=e.H; s.col=e.col; s.Lc=e.Lc; s.wk=[]
for f,i,k in e.blocks:
    rs=[vi.root(f,i+a,i+a+1) for a in range(k-1)]
    s.wk+= rs if k==2 else rs+rs
s.eff=[(k,mu,None) for k,mu,v in eff]
A=np.array([[float(x) for x in mu] for k,mu,v in eff]).T; b=-np.array([float(x) for x in e.Lc])
rows=[np.hstack([A,np.zeros_like(A)])]; lo=[b]; hi=[b]
rows.append(np.hstack([np.eye(n),-1e4*np.eye(n)])); lo.append(np.full(n,-np.inf)); hi.append(np.zeros(n))
pairs=[(a,c) for a in range(n) for c in conf[a] if a<c]
P=np.zeros((len(pairs),2*n))
for i,(a,c) in enumerate(pairs): P[i,n+a]=1;P[i,n+c]=1
rows.append(P); lo.append(np.full(len(pairs),-np.inf)); hi.append(np.ones(len(pairs)))
cuts=[]; out=[]
for it in range(maxit):
    Cm=np.zeros((len(cuts),2*n))
    for j,S in enumerate(cuts): Cm[j,[n+i for i in S]]=1
    AA=np.vstack(rows+[Cm]); L_=np.concatenate(lo+[np.full(len(cuts),-np.inf)]); H_=np.concatenate(hi+[np.array([len(S)-1 for S in cuts],dtype=float)])
    r=milp(np.r_[np.zeros(n),np.ones(n)],constraints=[LinearConstraint(AA,L_,H_)],integrality=np.r_[np.zeros(n),np.ones(n)],bounds=Bounds(np.zeros(2*n),np.r_[np.full(n,np.inf),np.ones(n)]))
    if r.status!=0: print('END',it,r.status,r.message[:50],flush=True); break
    S=tuple(i for i in range(n) if r.x[n+i]>0.5 and r.x[i]>1e-9)
    w,stt=vi.solve_w(s,S)
    sols,yst,K=vi.ysearch(s,S,20000)
    print(it,len(S),stt,'Y',len(sols),yst.split(' groups')[0],flush=True)
    out.append((S,stt,len(sols),yst)); cuts.append(S)
pickle.dump(out,open(vi.os.path.dirname(vi.CACHE)+f'/dall_{name}.pkl','wb'))
