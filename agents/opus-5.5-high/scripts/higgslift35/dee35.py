# ruff: noqa
import pickle,sys,collections,numpy as np
import build_higgslift as H
from build_readafter import simple,name
from scipy.optimize import Bounds, LinearConstraint, milp, linprog
d=pickle.load(open("local/lift/35exact.pkl","rb")); ids=d["ids"]; mu=d["m"]; comp=d["comp"]; of=lambda i:np.flatnonzero(comp==comp[np.flatnonzero(ids==i)[0]])
S=d["sel"][0][1]; c=H.Case(d,S); P=c.p; cs=[X for X in simple(d["roots"]) if np.abs(X@S[0]).max()>1e-6][0]
four=np.abs(P@cs.T).max(1)>1e-6; print("negative norm columns? p shape",P.shape)
full=np.flatnonzero(~c.neutral); v=np.flatnonzero(c.neutral&~c.hid); n=len(v)
u,s,vt=np.linalg.svd(P[v],full_matrices=False); T=vt[:(s>1e-8).sum()]; R=(P[v]@T.T).T
bad=c.bad[np.ix_(v,v)]; I,J=np.nonzero(np.triu(bad,1)); E=np.zeros((len(I),2*n)); E[np.arange(len(I)),n+I]=E[np.arange(len(I)),n+J]=1
fix=[LinearConstraint(np.c_[R,0*R],0,0),LinearConstraint(np.r_[np.ones(n),np.zeros(n)][None],1,1),LinearConstraint(np.c_[np.eye(n),-np.eye(n)],-np.inf,0),LinearConstraint(E,-np.inf,1)]
def best(need):
    con=fix+[LinearConstraint(np.r_[w[v].astype(float),np.zeros(n)][None],sh,np.inf) for w,sh in need]
    r=milp(np.r_[mu[v],np.zeros(n)],constraints=con,integrality=np.r_[np.zeros(n),np.ones(n)],bounds=Bounds(0,1),options=dict(time_limit=10))
    if r.x is None: return None
    on=r.x[:n]>1e-6; return v[on],r.x[:n][on],r.fun
is162=np.isin(np.arange(len(mu)),of(162))
def look(lab,g):
    if g is None: return print(lab,"none")
    o,uu,f=g; D,res,rk,_=np.linalg.lstsq(P[o],f-mu[o],rcond=1e-9)
    G=c.mass(o,uu); G=G.conj().T@G; K=np.real(np.diag(G)); mm=mu+P@D
    B=d["roots"][np.abs(d["roots"]@P[o].T).max(1)<1e-6]
    print(lab,"mean",round(f,4),"rank",rk,"of",len(o),"misfit",round(float(np.abs(P[o]@D+mu[o]-f).max()),6),"|D|",round(float(np.linalg.norm(D)),3),"left",sorted(name(x) for x in simple(B)),[int(ids[i]) for i in o])
    w=np.flatnonzero((mm<0)&~c.neutral)
    r=collections.Counter((round(float(mm[i]),4),round(float(K[i]),3),int(ids[np.flatnonzero(comp==comp[i])[0]]),("c" if c.col[i] else "")+("w" if c.weak[i] else "")+("e" if c.y[i] else ""),abs(float(c.y[i]))) for i in w)
    for k in sorted(r)[:14]: print("    mass",k[0],"push",k[1],"table",k[2],k[3],"Y",k[4],"states",r[k])
    h=of(144); print("    H:",np.round(mm[h],4).tolist(),"breaker",np.round(sorted(mm[of(139)]),4).tolist(),"squark",np.round(sorted(mm[of(145)]),4).tolist())
look("free",best([])); look("lifts Q",best([(is162,.1)])); look("breaks SU4",best([(four,.1)])); look("both",best([(four,.1),(is162,.1)]))
# best D of all: every field neutral for us may move D
A=np.r_[c.d["sel"][0][1]][:0]
m=len(T); w=full
for lab,drop in (("all coloured and electric, Higgs aside",np.isin(w,np.flatnonzero(c.higgs))),("everything that is not neutral",np.zeros(len(w),bool))):
    q=w[~drop]
    for low in (.0384,.1,1.):
        r=linprog(np.r_[np.zeros(m),-1],A_ub=np.r_[np.c_[-(P[q]@T.T),np.ones(len(q))],np.c_[-(P[v]@T.T),np.zeros(n)]],b_ub=np.r_[mu[q],mu[v]+low],bounds=(None,None))
        print(lab,"neutrals above",-low,"highest least",None if r.x is None else round(-r.fun,4), None if r.x is None else ("Higgs then",np.round(sorted((mu+P@(T.T@r.x[:m]))[c.higgs])[:6],4).tolist()))
