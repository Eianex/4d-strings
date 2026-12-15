# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-three-families.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/vi_three
import vi, vif, sys, time, pickle
import numpy as np
from scipy.optimize import linprog
from collections import Counter
from spin1 import SP1
from fractions import Fraction as F
name=sys.argv[1]; seed=int(sys.argv[2]); N=int(sys.argv[3])
e=vif.EmbF(SP1[name]); eff=e.eff; n=len(eff)
conf=vif.conflicts(e)
class Shim: pass
s=Shim(); s.H=e.H; s.col=e.col; s.Lc=e.Lc
s.wk=[]
for f,i,k in e.blocks:
    rs=[vi.root(f,i+a,i+a+1) for a in range(k-1)]
    s.wk+= rs if k==2 else rs+rs
st,ix=vif.index()
s.eff=[(k,mu,{st[j]:F(round(float(v[j])*1e6),10**6) for j in np.nonzero(np.abs(v)>1e-9)[0]}) for k,mu,v in eff]
A=np.array([[float(x) for x in mu] for k,mu,v in eff]).T; b=-np.array([float(x) for x in e.Lc])
rng=np.random.default_rng(seed); sups=Counter()
for _ in range(N):
    order=rng.permutation(n); ch=[]; ban=set()
    for i in order:
        if i in ban: continue
        ch.append(i); ban|=conf[i]; ban.add(i)
    r=linprog(rng.exponential(size=len(ch)),A_eq=A[:,ch],b_eq=b,bounds=[(0,None)]*len(ch),method='highs')
    if r.status==0: sups[tuple(sorted(ch[k] for k in range(len(ch)) if r.x[k]>1e-9))]+=1
print(name,'supports',len(sups),flush=True)
res=[]
for sup in sups:
    w,stt=vi.solve_w(s,sup)
    if w is None: print('skip',stt); continue
    sols,yst,K=vi.ysearch(s,sup,5000)
    deg,_=vi.fcheck(s,sup,block=False)
    res.append((sup,w,len(sols),yst,deg))
    print(len(sup),'Y',len(sols),yst.split(' groups')[0],'F',deg,flush=True)
pickle.dump(res,open(vi.os.path.dirname(vi.CACHE)+f'/dtype_{name}_{seed}.pkl','wb'))
