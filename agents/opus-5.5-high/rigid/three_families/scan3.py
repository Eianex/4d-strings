# ruff: noqa  -- exploratory scratch script (notes/rigid-three-families.md); run from the repo root
import sys, time, pickle, os
sys.path.insert(0,'tests')
import test_rigid_family_number as tf
from collections import Counter
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
t0=time.time()
f=tf._fields(tf._A_VII)
print('fields',sum(f.values()),time.time()-t0,flush=True)
net=tf._net_irreps(f)
states=sorted({q for q,t in f})
L=[sum(q[i]*n for (q,t),n in f.items()) for i in range(22)]
labs={q:tf._labels(q) for q in states}
def occ(part):
    # occupation numbers n_i in {0,1} of a minuscule weight from Dynkin labels
    for n1 in (0,1):
        n=[n1]
        for l in part: n.append(n[-1]-l)
        if all(x in (0,1) for x in n): return n
    raise ValueError(part)
OCC={q:[occ(p) for p in labs[q]] for q in states}
def func(emb):
    W=[[w for c,k in rep for w in tf._irrep_weights(c,k)] for rep in emb]
    def phi(q):
        tot=[0,0,0]
        for fct,n in enumerate(OCC[q]):
            for i,x in enumerate(n):
                if x:
                    for j in range(3): tot[j]+=W[fct][i][j]
        return tuple(tot)
    return phi
Lnp=np.array([float(x) for x in L])
def cone_ok(emb):
    phi=func(emb)
    ws=[q for q in states if phi(q)==(0,0,0)]
    if not ws: return False,0
    A=np.array([[float(x) for x in q] for q in ws]).T
    res=linprog(np.zeros(len(ws)),A_eq=A,b_eq=-Lnp,bounds=[(0,None)]*len(ws),method='highs')
    return res.status==0,len(ws)
out=[]
for emb in tf._embeddings(net):
    n,ok=tf._family_number(net,emb)
    if ok and abs(n)==3:
        c,nw=cone_ok(emb)
        out.append((emb,n,c,nw))
print('n=3 family-type',len(out),'FI-compatible',sum(1 for o in out if o[2]),time.time()-t0,flush=True)
pickle.dump(out,open('local/scratch/threefam/scan3.pkl','wb'))
for emb,n,c,nw in out:
    if c: print(n,nw,emb)
