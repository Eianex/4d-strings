# ruff: noqa
import pickle,numpy as np
import build_higgslift as H
from scipy.optimize import linprog
d=pickle.load(open("local/lift/35exact.pkl","rb")); ids=d["ids"]; mu=d["m"]; comp=d["comp"]; of=lambda i:np.flatnonzero(comp==comp[np.flatnonzero(ids==i)[0]])
c=H.Case(d,d["sel"][0][1]); P=c.p; q0=np.flatnonzero(~c.neutral); N=np.flatnonzero(c.neutral)
u,s,vt=np.linalg.svd(P[N],full_matrices=False); T=vt[:(s>1e-8).sum()]
def cert(q,lab):
    # steepest combination of the fields q without charge under what the neutrals can break
    r=linprog(mu[q],A_eq=np.r_[(P[q]@T.T).T,np.ones((1,len(q)))],b_eq=np.r_[np.zeros(len(T)),1],bounds=(0,1))
    if r.x is None: return print(lab,"no combination: some D lifts them all")
    on=np.flatnonzero(r.x>1e-7); t={}
    for i in on: k=int(ids[np.flatnonzero(comp==comp[q[i]])[0]]); t[k]=t.get(k,0)+round(float(r.x[i]),3)
    print(lab,"highest least",round(r.fun,4),"by tables",t,"masses",{k:round(float(mu[of(k)][0]),4) for k in t},"forbidden pairs inside",int(c.bad[np.ix_(q[on],q[on])].sum())//2)
cert(q0,"all")
can=set()
for z in c.d["prod"]:
    for s_ in z:
        if c.neutral[s_]: can|={int(t) for t in z if t!=s_}
free=np.array([i for i in q0 if i not in can]); cert(free,"those no neutral weighs")
print("tables no neutral weighs",sorted({int(ids[np.flatnonzero(comp==comp[i])[0]]) for i in free}))
cert(np.array([i for i in q0 if i not in set(of(144))]),"all but H")
cert(np.array([i for i in free if i not in set(of(144))]),"unweighed but H")
cert(of(144),"H alone")
w=np.flatnonzero(c.col); cert(w,"colour")
print("H charges broken by neutrals, norm",np.round(np.linalg.norm(P[of(144)]@T.T,axis=1),3))
