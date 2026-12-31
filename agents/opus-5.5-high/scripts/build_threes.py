#!/usr/bin/env python3
# ruff: noqa
"""build-m72vac: what our fields feel of the three U(1) that D = 0 leaves whole in place (69,31,24,2,3) of build-nine31: three complete 27 of E6 (report build-m72vac.md)

Run with PURE = the scratch folder of build_onesize.py (it reads the classes of build_line3) and MOTHER=13,26,31.
"""
import sys,os,collections,pathlib; sys.path[:0]=[str(pathlib.Path(__file__).resolve().parent),os.environ["PURE"]]
import numpy as np, pickle, build_line3 as B, build_m72vac as V, itertools
C=collections.Counter
o=(69,31,24,2,3); x=B.look(o,B.classes())[1]; X,lab,sm=x["X"],x["lab"],x["sm"]
s=1 if any(tuple(w)==(0,0,0,6) for w in x["left"]) else -1
y=np.round(s*6*X@sm[3],2)+0.; c=np.round(s*X@sm[:2].T).astype(int); w=np.round(s*X@sm[2]).astype(int)
Nall=np.flatnonzero(x["N"]); N=Nall[B.flat(X[Nall],X.sum(0))]
print("neutral",len(Nall),"on",len(N),"groups",x["group"],"seen",x["seen"],"hidden",x["force"],"trace^2",(X.sum(0)@X.sum(0)))
print("sectors of on", C((lab[i][0],lab[i][1]) for i in N))
# U(1) left: orthogonal to on fields and ours and hidden
hid=[r for r in B.blocks(x["g"]) if B.name(r)[0]=="SU(5)" and not (abs(r@sm.T)>1e-6).any()][0]
full=np.linalg.svd(np.vstack([x["g"],X]),full_matrices=False); full=full[2][full[1]>1e-6]
A=np.vstack([sm,hid,X[N]]); U=full.T@np.linalg.svd(A@full.T)[2][np.linalg.matrix_rank(A@full.T,tol=1e-6):].T if 1 else 0
U=U.T; print("U(1) left",len(U),"anomaly trace",np.round(U@X.sum(0),4))
from build_onesize import kinds
at=lambda z,ww,yy: np.flatnonzero((c==z).all(1)&(w==ww)&(abs(y-yy)<.02))
K=dict(Q=at((1,0),1,1),u=at((-1,0),0,-4),d=at((-1,0),0,2),D=at((1,0),0,-2),L=at((0,0),1,-3),Hu=at((0,0),-1,3),e=at((0,0),0,6),eb=at((0,0),0,-6),N=Nall)
G=U@X.T
for k,i in K.items(): print(k,len(i),{str(tuple((np.round(q,3)+0.).tolist())):n for q,n in C(tuple(np.round(q,3)+0.) for q in G[:,i].T).items()})
pickle.dump(dict(X=X,y=y,c=c,w=w,lab=lab,N=N,Nall=Nall,K=K,U=U,sm=sm,g=x["g"],hid=hid,s=s),open(V.WORK/"A.pkl","wb"))
P=V.Products(dict(Q=np.round(X*72).astype(np.int32),K=np.array([z[:2] for z in lab]),h=np.round(np.array([z[2] for z in lab])*6).astype(int),mods=(6,3)),N,most=4)
L2=at((0,0),-1,-3)
print("Q u Hu",{(int(q),int(u)):[P.least(q,u,h) for h in K["Hu"]] for q in K["Q"] for u in K["u"]},"cols",K["Hu"])
print("Q d Hd (cols L weak-)",[int(i) for i in L2]);
for q in K["Q"]:
    for d in K["d"]: print("  ",int(q),int(d),[P.least(q,d,h) for h in L2])
