# ruff: noqa
import pickle,collections,numpy as np
import build_higgslift as H
from build_readafter import simple,name
from scipy.optimize import Bounds, LinearConstraint, milp
d=pickle.load(open("local/lift/35exact.pkl","rb")); ids=d["ids"]; mu=d["m"]
S=d["sel"][0][1]; c=H.Case(d,S); cs=[X for X in simple(d["roots"]) if np.abs(X@S[0]).max()>1e-6][0]
four=(np.abs(c.p@cs.T).max(1)>1e-6)
for lab,w in (("blind to the lock",c.neutral&~c.hid),("any neutral",c.neutral)):
    v=np.flatnonzero(w); n=len(v); f=four[v].astype(float); print(lab,"neutral in a 4:",[(int(ids[i]),round(float(mu[i]),4)) for i in v[four[v]]])
    u,s,vt=np.linalg.svd(c.p[v],full_matrices=False); R=(c.p[v]@vt[:(s>1e-8).sum()].T).T
    bad=c.bad[np.ix_(v,v)]; I,J=np.nonzero(np.triu(bad,1)); E=np.zeros((len(I),2*n)); E[np.arange(len(I)),n+I]=E[np.arange(len(I)),n+J]=1
    con=[LinearConstraint(np.c_[R,0*R],0,0),LinearConstraint(np.r_[np.ones(n),np.zeros(n)][None],1,1),LinearConstraint(np.c_[np.eye(n),-np.eye(n)],-np.inf,0),LinearConstraint(E,-np.inf,1)]
    go=lambda cost,extra=[]: milp(cost,constraints=con+extra,integrality=np.r_[np.zeros(n),np.ones(n)],bounds=Bounds(0,1),options=dict(time_limit=12))
    r=go(np.r_[-f,np.zeros(n)]); print("  largest share in the 4s",-r.fun,"bound",-r.mip_dual_bound)
    if -r.fun<1e-6: continue
    for sh in (.05,.1,.2):
        r=go(np.r_[mu[v],np.zeros(n)],[LinearConstraint(np.r_[f,np.zeros(n)][None],sh,np.inf)])
        if r.x is None: print(sh,"none"); continue
        on=r.x[:n]>1e-6; o,uu=v[on],r.x[:n][on]; G=c.mass(o,uu); G=G.conj().T@G; B=d["roots"][np.abs(d["roots"]@c.p[o].T).max(1)<1e-6]; full=np.flatnonzero(~c.neutral)
        print("  share",sh,round(r.fun,5),round(r.mip_dual_bound,5),[(int(ids[i]),round(float(x),3),round(float(mu[i]),4)) for i,x in zip(o,uu)],"left",sorted(name(x) for x in simple(B)),c.lift(mu,o,uu))
        for x in (0,.1,.3): e=np.linalg.eigvalsh(np.diag(mu[full])+x*G[np.ix_(full,full)]); print("     x",x,[(float(k),q) for k,q in sorted(collections.Counter(np.round(e,4)).items())][:4])
