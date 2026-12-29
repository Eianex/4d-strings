# ruff: noqa: B007, B023, B905, C408, E501, E701, E702, E731, E741
r"""Can another U(1) make a neutral field with B - L parity-even in M46 or M47?  (task m46-children, step 1)

All elements of order 2 of the torus that commute with colour and weak and give the right odd / even counts of the known kinds (the extra pairs with fractional charge not asked).  For each: U(1)s on the odd known matter that no even neutral field breaks, D = 0 not asked.
Run: python m46_parity.py PARENTS.json
"""
import json
import sys
from collections import Counter

import numpy as np
from low_ky_pass import left
from sixth_lattices_tests import model
from sixth_susy_parity import WANT, Even, coordinates, solve2, species

for o in json.load(open(sys.argv[1])):
    M=model("a4",o|{"y":np.array(o["y"]),"V":tuple(o["V"])}); a=M.at; N=a["N"]
    E,f=coordinates(M.P,np.vstack([M.c,M.w])); X=f(M.P)%2; K=solve2(f(np.vstack([M.c,M.w]))%2,len(E)); S=species(M); n=len(K)
    KX=(K@X.T)%2; out=Counter(); best=[]
    m=np.arange(1<<n); B=((m[:,None]>>np.arange(n))&1).astype(np.uint8)
    # known-matter counts only
    ok=np.ones(len(m),bool)
    od=lambda U,i:((B[i].astype(np.float32)@KX[:,U].astype(np.float32)).astype(int)&1)
    lost=np.zeros(len(m))
    kn=np.arange(len(m))
    for nm,y,I,J in S:
        if (nm,y) in WANT:
            A,Bb=od(I,kn).sum(1),od(J,kn).sum(1); w=WANT[nm,y]
            t=(A-Bb==w)&((len(I)-A)-(len(J)-Bb)==0)
            if (nm,y)==("(1,2)",3.): t&=(len(I)-A)>0
            kn=kn[t]
    print(o["name"],"torus elements",len(m),"right on known kinds",len(kn))
    Zs=B[kn]@K%2; good=0; res=Counter()
    for z,i in zip(Zs,kn):
        odd=(X@z%2).astype(bool); ev=N[~odd[N]]
        if not len(ev): continue
        G=np.vstack([M.c,M.w,M.Y[None],M.P[ev]]); s=np.linalg.svd(G); k=s[2][int((s[1]>1e-6).sum()):]
        I0=np.concatenate([a[x][odd[a[x]]] for x in ("Q+","u","d","e","L-")])
        r=int(np.linalg.matrix_rank(M.P[I0]@k.T,tol=1e-6)) if len(k) else 0
        bad=[(nm,float(y),int(odd[I].sum()),int(odd[J].sum()),len(I)) for nm,y,I,J in S if (nm,y) not in WANT and odd[I].sum()!=odd[J].sum()]
        res[(r,sum(abs(b[2]-b[3]) for b in bad))]+=1
        if r==0: best.append((sum(abs(b[2]-b[3]) for b in bad),bad,len(ev),z))
    print("(U(1) left on odd matter, unmatched pairs):",sorted(res.items())); best.sort(key=lambda b:(b[0],-b[2]))
    seen=set()
    for b in best[:200]:
        odd=(X@b[3]%2).astype(bool); v=Even(M,odd,[]); d=bool(len(v.p) and v.solvable())
        lf=left(v.prepare()) if d else None
        k=(b[0],str(b[1]),b[2],d,lf)
        if k in seen: continue
        seen.add(k); print(k,flush=True)
