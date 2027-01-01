# ruff: noqa
import pickle,numpy as np
import build_higgslift as H
from scipy.optimize import Bounds, LinearConstraint, milp, linprog
d=pickle.load(open("local/lift/35exact.pkl","rb")); ids=d["ids"]; mu=d["m"]; comp=d["comp"]; of=lambda i:np.flatnonzero(comp==comp[np.flatnonzero(ids==i)[0]])
c=H.Case(d,d["sel"][0][1]); P=c.p; q0=np.flatnonzero(~c.neutral); v=np.flatnonzero(c.neutral&~c.hid); n=len(v)
h,Q,B=of(144),of(145),of(139)
t=next((i,j,k) for i in h for j in Q for k in B if np.abs(P[i]+P[j]+P[k]).max()<1e-9); print("charges of one triple add to zero:",[int(ids[i]) for i in t],"sum of masses",round(float(mu[list(t)].sum()),4),"product?",bool(c.bad[t[0],t[1]]))
u,s,vt=np.linalg.svd(P[v],full_matrices=False); T=vt[:(s>1e-8).sum()]; R=(P[v]@T.T).T
bad=c.bad[np.ix_(v,v)]; I,J=np.nonzero(np.triu(bad,1)); E=np.zeros((len(I),2*n)); E[np.arange(len(I)),n+I]=E[np.arange(len(I)),n+J]=1
w=np.isin(v,np.r_[of(162),of(219)]).astype(float)
fix=[LinearConstraint(np.c_[R,0*R],0,0),LinearConstraint(np.r_[np.ones(n),np.zeros(n)][None],1,1),LinearConstraint(np.c_[np.eye(n),-np.eye(n)],-np.inf,0),LinearConstraint(E,-np.inf,1)]
go=lambda cost,extra=[]: milp(cost,constraints=fix+extra,integrality=np.r_[np.zeros(n),np.ones(n)],bounds=Bounds(0,1),options=dict(time_limit=10))
r=go(np.r_[-w,np.zeros(n)]); print("largest push per x",round(-r.fun,4),"bound",round(-r.mip_dual_bound,4))
for sh in (.1,.15,.2,.25,.3,.4):
    r=go(np.r_[mu[v],np.zeros(n)],[LinearConstraint(np.r_[w,np.zeros(n)][None],sh,np.inf)])
    if r.x is None: print(sh,"none"); continue
    on=r.x[:n]>1e-6; o,uu=v[on],r.x[:n][on]; G=c.mass(o,uu); G=np.real(np.diag(G.conj().T@G)); x=.0327/sh
    # any D of the charges the set breaks: highest least of our fields at that x
    a,b,z=np.linalg.svd(P[o],full_matrices=False); t_=z[:(b>1e-8).sum()]
    f=lambda X:-linprog(np.r_[np.zeros(len(t_)),-1],A_ub=np.c_[-(P[q0]@t_.T),np.ones(len(q0))],b_ub=mu[q0]+X*G[q0],bounds=(None,None)).fun
    D=np.linalg.lstsq(P[o],r.fun-mu[o],rcond=1e-9)[0]; mm=mu+P@D+x*G
    print("push",sh,"mean",round(r.fun,4),"bound",round(r.mip_dual_bound,4),"x for zero sum",round(x,3),"| best D of the set: least of ours at x = 0, that x, 0.42:",[round(f(X),4) for X in (0,x,.42)],"| D of the set itself: H",np.round(mm[h],3).tolist(),"least",round(float(mm[q0].min()),3),[(int(ids[i]),round(float(g),2)) for i,g in zip(o,uu)])
