# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-three-families.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/vi_three
import vi, sys, time, pickle
from embs import EMBS
import numpy as np
from scipy.optimize import linprog
from collections import Counter
name=sys.argv[1]; seed=int(sys.argv[2]); N=int(sys.argv[3])
e=vi.Emb(EMBS[name]); D0=vi.os.path.dirname(vi.CACHE)
A=np.array([[float(x) for x in mu] for k,mu,v in e.eff]).T
b=-np.array([float(x) for x in e.Lc])
def feas(S):
    r=linprog(np.zeros(len(S)),A_eq=A[:,list(S)],b_eq=b,bounds=[(0,None)]*len(S),method='highs')
    return r.status==0
rng=np.random.default_rng(seed)
t0=time.time()
sups=vi.sample(e,seed,N)
mins=set()
for s in sups:
    S=list(s)
    for i in rng.permutation(len(s)):
        x=s[i]
        T=[y for y in S if y!=x]
        if feas(T): S=T
    mins.add(tuple(sorted(S)))
print(name,'vertex supports',len(sups),'minimal',len(mins),Counter(len(m) for m in mins),round(time.time()-t0,1),flush=True)
res=[]
for m in mins:
    w,st=vi.solve_w(e,m)
    if w is None: print('?',st); continue
    sols,yst,K=vi.ysearch(e,m,5000)
    res.append((m,w,len(sols),yst))
    print(len(m),'Y',len(sols),yst,flush=True)
pickle.dump(res,open(f'{D0}/minsup_{name}_{seed}.pkl','wb'))
