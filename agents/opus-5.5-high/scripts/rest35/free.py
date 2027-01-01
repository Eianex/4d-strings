# ruff: noqa
"""lowest group of neutrals with D = 0 and every product up to order N absent (F = 0 term by term)"""
import sys,pickle,itertools,time,collections,numpy as np
from prod import *
from scipy.optimize import Bounds,LinearConstraint,milp
from scipy.sparse import csr_matrix
wp=np.round(72*p).astype(np.int64); at=collections.defaultdict(list)
for a in range(len(p)): at[tuple(wp[a].tolist())].append(a)
def cuts_of(on,most):
    """supports in ON that give a derivative F_a different from zero, product of up to MOST fields"""
    out={}
    for n in range(2,most):
        for t in itertools.combinations_with_replacement(on,n):
            if any(set(x)<=set(t) for x in out): continue
            for b in at.get(tuple((-wp[list(t)].sum(0)).tolist()),()):
                if ok(z[[*t,b]].sum(0))==2: out.setdefault(tuple(sorted(set(t))),(n+1,(*t,b))); break
    return out
P34=pickle.load(open("local/rest/prod34.pkl","rb"))
def start(v,most=4):
    V=set(v.tolist()); cut={tuple(sorted((int(a),int(b)))) for a in v for b in v if a<b and d["root"][a,b]}
    for n in range(3,most+1):
        for t in P34[n]:
            for i in range(n):
                q=tuple(sorted(set(t[:i]+t[i+1:])))
                if set(q)<=V: cut.add(q)
    return {q for q in cut if not any(tuple(x) in cut for k in range(1,len(q)) for x in itertools.combinations(q,k))}
def solve(v,cut,mu,limit=20,need=()):
    n=len(v); ix={int(a):k for k,a in enumerate(v)}
    u,sv,vt=np.linalg.svd(p[v],full_matrices=False); R_=(p[v]@vt[:(sv>1e-8).sum()].T).T
    I=[i for i,q in enumerate(cut) for a in q]; J=[n+ix[a] for q in cut for a in q]
    E=csr_matrix((np.ones(len(I)),(I,J)),(len(cut),2*n))
    con=[LinearConstraint(np.c_[R_,0*R_],0,0),LinearConstraint(np.r_[np.ones(n),np.zeros(n)][None],1,1),LinearConstraint(np.c_[np.eye(n),-np.eye(n)],-np.inf,0)]
    if len(cut): con.append(LinearConstraint(E,-np.inf,[len(q)-1 for q in cut]))
    for w,sh in need: con.append(LinearConstraint(np.r_[np.isin(v,w).astype(float),np.zeros(n)][None],sh,np.inf))
    r=milp(np.r_[mu[v],np.zeros(n)],constraints=con,integrality=np.r_[np.zeros(n),np.ones(n)],bounds=Bounds(0,1),options=dict(time_limit=limit))
    if r.x is None: return None
    on=r.x[:n]>1e-6; return r.fun,r.mip_dual_bound,v[on],r.x[:n][on]
def lowest(v,most,mu=d["m"],seconds=50,need=()):
    cut=start(v,min(most,4)); t0=time.time(); k=0
    while time.time()-t0<seconds:
        g=solve(v,cut,mu,need=need); k+=1
        if g is None: return None,k,len(cut)
        new=cuts_of(g[2].tolist(),most)
        if not new: return g,k,len(cut)
        cut|=set(new)
    return "clock",g,k
if __name__=="__main__":
    v=np.flatnonzero(c.neutral&~c.hid); wh=c.neutral
    for most in map(int,sys.argv[1].split(",")):
        g=lowest(v,most); 
        if g[0] is None or isinstance(g[0],str): print(most,g); continue
        (f,b,on,u),k,m=g
        print("free up to order",most,"mean",round(f,5),"bound",round(b,5),"rounds",k,"cuts",m,[(int(ids[i]),round(float(x),3),round(float(d["m"][i]),4)) for i,x in zip(on,u)],flush=True)
        pickle.dump((on,u),open(f"local/rest/free{most}.pkl","wb"))
