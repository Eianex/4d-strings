# ruff: noqa
import pickle,numpy as np,build_higgslift as H
from build_readafter import simple
from scipy.optimize import linprog
d=pickle.load(open("local/lift/twelve/61.pkl","rb")); S=d["sel"][0][1]; c=H.Case(d,S); N=np.flatnonzero(c.neutral); X=[X for X in simple(d["roots"]) if np.abs(X@S[0]).max()>1e-6][0]; f=np.abs(c.p[N]@X.T).max(1)>1e-6
r=linprog(-f.astype(float),A_eq=np.c_[c.p[N],np.ones(len(N))].T,b_eq=np.r_[np.zeros(c.p.shape[1]),1],bounds=(0,1)); print("61 share without products",-r.fun if r.x is not None else None)
import collections
for i in N[f]: k=d["comp"][i]; v=np.flatnonzero(d["comp"]==k); print(int(d["ids"][i]),"SU(6) states in the table",len(np.unique(np.round(c.p[v]@np.linalg.pinv(X)@X,4),axis=0)),"table",len(v),"sec",d["sec"][i].tolist())
Xr=[x for x in simple(d["roots"]) if np.abs(x@S[0]).max()>1e-6][0]
# generator of SU(6) that commutes with colour and the rest: direction of the neutral weights
W=c.p[N[f]]@np.linalg.pinv(Xr)@Xr; print("neutral weights inside SU(6), mutual products",np.round(W@W.T,2).tolist())
