# ruff: noqa  -- exploratory scratch script (session 20)
import sys,numpy as np,sympy as sp
from collections import Counter
from scipy.optimize import linprog
sys.path.insert(0,'tests')
import test_rigid_non_chiral as t
R=t._root_charges(); RS={tuple(R.row(i)) for i in range(R.rows)}; roots=RS|{tuple(-x for x in r) for r in RS}
a=tuple(int(x) for x in sys.argv[1].split(','))
fl=t._rigid_fields(a); qs=sorted(set(tuple(q) for q,_,_ in fl))
L=np.array([float(sum(q[i] for q,_,_ in fl)) for i in range(22)])
n=len(qs); conf=[set() for _ in qs]
for i in range(n):
    for j in range(i+1,n):
        if tuple(x-y for x,y in zip(qs[i],qs[j])) in roots: conf[i].add(j); conf[j].add(i)
print('weights',n,'avg conflicts',sum(map(len,conf))/n)
rng=np.random.default_rng(int(sys.argv[2])); found=Counter(); sups=set()
for trial in range(int(sys.argv[3])):
    order=rng.permutation(n); chosen=[]; banned=set()
    for i in order:
        if i in banned: continue
        chosen.append(i); banned|=conf[i]; banned.add(i)
    S=np.array([[float(x) for x in qs[i]] for i in chosen]).T
    res=linprog(np.r_[rng.exponential(size=len(chosen)),0],A_eq=np.hstack([S,L[:,None]]),b_eq=np.zeros(22),bounds=[(0,None)]*len(chosen)+[(1,1)],method='highs')
    found[res.status==0]+=1
    if res.status==0: sups.add(tuple(qs[chosen[k]] for k in range(len(chosen)) if res.x[k]>1e-9))
print(found,'distinct',len(sups))
import pickle; pickle.dump(sups,open(sys.argv[4],'wb'))
