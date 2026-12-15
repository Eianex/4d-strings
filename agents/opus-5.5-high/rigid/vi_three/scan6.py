# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-three-families.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/vi_three
import sys, time, pickle
sys.path.insert(0,'tests')
import test_rigid_family_number as tf
from collections import Counter
import numpy as np
from scipy.optimize import linprog
A_VI=(2,4,2,2,4,0,0,0,0,0,3,1,2,3,4,5,0,0,1,4,0,0)
t0=time.time()
f=tf._fields(A_VI)
print('fields',sum(f.values()),len(f),len({q for q,t in f}),time.time()-t0,flush=True)
net=tf._net_irreps(f)
for lab,n in net.items(): print(tf._name(lab),n)
states=sorted({q for q,t in f})
L=[sum(q[i]*n for (q,t),n in f.items()) for i in range(22)]
def occ(part):
    for n1 in (0,1):
        n=[n1]
        for l in part: n.append(n[-1]-l)
        if all(x in (0,1) for x in n): return n
OCC={q:[occ(p) for p in tf._labels(q)] for q in states}
b=-np.array([float(x) for x in L])
out=[]
for emb in tf._embeddings(net):
    n,ok=tf._family_number(net,emb)
    if not(ok and abs(n)==3): continue
    W=[[w for c,k in rep for w in tf._irrep_weights(c,k)] for rep in emb]
    neutral=[q for q in states if all(sum(W[fc][i][j] for fc,o in enumerate(OCC[q]) for i,x in enumerate(o) if x)==0 for j in range(3))]
    A=np.array([[float(x) for x in q] for q in neutral]).T
    res=linprog(np.zeros(len(neutral)),A_eq=A,b_eq=b,bounds=[(0,None)]*len(neutral),method='highs')
    colour=tuple(fc for fc,rep in enumerate(emb) if any(c!=(0,0) for c,_ in rep))
    out.append((emb,n,colour,res.status==0,len(neutral)))
st=Counter((o[2],o[3]) for o in out)
print(st)
pickle.dump(dict(out=out,L=L),open(sys.argv[1],'wb'))
print(time.time()-t0)
