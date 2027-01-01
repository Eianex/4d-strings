# ruff: noqa
"""48, 49, 61, 62, 71, 72: limits of any D among what no neutral weighs, and can the neutrals break the force that holds colour?"""
import pickle,numpy as np,build_higgslift as H
from build_readafter import simple,name
from scipy.optimize import Bounds,LinearConstraint,milp
for nm in (35,48,49,61,62,71,72):
    d=pickle.load(open(f"local/lift/twelve/{nm}.pkl","rb"))
    if "twin" in d: print(nm,d); continue
    mu=d["m"]
    for pl,S in d["sel"]:
        c=H.Case(d,S); q0=np.flatnonzero(~c.neutral); N=np.flatnonzero(c.neutral); a,on=H.least(c,mu,q0,N); first={k:int(d["ids"][np.flatnonzero(d["comp"]==k)[0]]) for k in set(d["comp"])}
        X=[X for X in simple(d["roots"]) if np.abs(X@S[0]).max()>1e-6][0]; f=np.abs(c.p[N]@X.T).max(1)>1e-6; n=len(N)
        u,s,vt=np.linalg.svd(c.p[N],full_matrices=False); R=(c.p[N]@vt[:(s>1e-8).sum()].T).T; bad=c.bad[np.ix_(N,N)]; I,J=np.nonzero(np.triu(bad,1)); E=np.zeros((len(I),2*n)); E[np.arange(len(I)),n+I]=E[np.arange(len(I)),n+J]=1
        con=[LinearConstraint(np.c_[R,0*R],0,0),LinearConstraint(np.r_[np.ones(n),np.zeros(n)][None],1,1),LinearConstraint(np.c_[np.eye(n),-np.eye(n)],-np.inf,0)]+([LinearConstraint(E,-np.inf,1)] if len(I) else [])
        r=milp(np.r_[-f.astype(float),np.zeros(n)],constraints=con,integrality=np.r_[np.zeros(n),np.ones(n)],bounds=Bounds(0,1),options=dict(time_limit=6))
        print(pl,d["forces"],"| colour inside",name(X),"| negative: Higgs",int(((mu<-1e-6)&c.higgs).sum()),"colour",int(((mu<-1e-6)&c.col).sum()),"| all of ours, best D leaves the worst at",a if a is None else round(a,4),"stopped by",None if on is None else sorted({(first[d["comp"][i]],round(float(mu[i]),4)) for i in on}),"| neutral fields that feel that force",int(f.sum()),"greatest share",None if r.x is None else round(-r.fun,3),flush=True)
