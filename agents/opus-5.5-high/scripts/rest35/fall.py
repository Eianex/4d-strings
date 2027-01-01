# ruff: noqa
"""tree energy of the 117 neutral fields of E35 (D^2/2 with roots, F of the products of three and four with invariant couplings): descend from the origin; units: V / g^2, M_s = 1"""
import sys,pickle,time,collections,itertools,numpy as np
from free import *
from scipy.optimize import minimize
g2=.39
v=np.flatnonzero(c.neutral&~c.hid); n=len(v); ix={int(a):k for k,a in enumerate(v)}; comp=d["comp"]; wpv=wp[v]
RT=[r for r in d["roots"]]
# lowering maps: for every root, pairs (i -> j) in the same multiplet
E=[]
for r in np.round(72*np.array(RT)).astype(np.int64):
    pr=[(ix[a],ix[b]) for a in map(int,v) for b in at.get(tuple((wp[a]-r).tolist()),()) if b in ix and comp[a]==comp[b]]
    if pr: E.append(pr)
def invariants(terms,rng):
    """couplings of the products TERMS (tuples of positions) left whole by the forces, one random vector per set of multiplets, entries of size one"""
    by=collections.defaultdict(list)
    for t in terms: by[tuple(sorted(comp[list(t)].tolist()))].append(tuple(sorted(ix[a] for a in t)))
    T,co=[],[]; lost=0
    for L in by.values():
        pos={t:k for k,t in enumerate(L)}; rows=[]
        for pr in E:
            m=dict(pr); out=collections.defaultdict(lambda: np.zeros(len(L)))
            for t,k in pos.items():
                for q in range(len(t)):
                    if t[q] in m: out[tuple(sorted(t[:q]+(m[t[q]],)+t[q+1:]))][k]+=1
            rows+=list(out.values())
        if rows:
            u,s_,vt=np.linalg.svd(np.array(rows)); rk=(s_>1e-9).sum(); N=vt[rk:]
        else: N=np.eye(len(L))
        if not len(N): lost+=1; continue
        w=rng.normal(size=len(N))@N; w/=np.abs(w).max(); T+=L; co+=w.tolist()
    return np.array(T),np.array(co)*1.,lost
def build(seed,lam4,keys=None):
    rng=np.random.default_rng(seed); T3,c3,l3=invariants([t for t in P34[3] if set(t)<=set(ix)],rng); T4,c4,l4=invariants([t for t in P34[4] if set(t)<=set(ix)],rng)
    return (T3,c3),(T4,c4*lam4*np.sqrt(g2)),(len(T3),l3,len(T4),l4)
Pv=p[v]; Pv=Pv[:,np.abs(Pv).max(0)>1e-9]
def energy(mu,W):
    def dW(f):
        F=np.zeros(n,complex)
        for T,co in W:
            X=f[T]
            for q in range(T.shape[1]): F+=np.bincount(T[:,q],co*np.prod(np.delete(X,q,1),1).real,n)+1j*np.bincount(T[:,q],co*np.prod(np.delete(X,q,1),1).imag,n)
        return F
    def V(y):
        f=y[:n]+1j*y[n:]; a=np.abs(f)**2; D=Pv.T@a; G=mu*f+(Pv@D)*f; val=mu@a+D@D/2
        for pr in EE:
            i,j=pr; t=np.sum(f[i].conj()*f[j]); val+=abs(t)**2/2; np.add.at(G,i,np.conj(t)*f[j]/2); np.add.at(G,j,t*f[i]/2)
        F=dW(f); val+=np.sum(np.abs(F)**2); H_=np.zeros(n,complex)  # d/d f* of |F|^2 = conj(dF_a/df_b) F_a
        for T,co in W:
            X=f[T]; k=T.shape[1]
            for a_ in range(k):
                for b_ in range(k):
                    if a_!=b_:
                        w=co*np.prod(np.delete(X,[a_,b_],1),1) if k>2 else co
                        z_=w.conj()*F[T[:,a_]]; H_+=np.bincount(T[:,b_],z_.real,n)+1j*np.bincount(T[:,b_],z_.imag,n)
        G=G+H_; return val,2*np.r_[G.real,G.imag]
    return V
EE=[(np.array([a for a,_ in pr]),np.array([b for _,b in pr])) for pr in E]
if __name__=="__main__":
    print("roots that act",len(E),"neutral",n)
    mu=d["m"][v]
    for lam in map(float,sys.argv[1].split(",")):
        for seed in range(int(sys.argv[2])):
            W3,W4,inf=build(seed,lam); V=energy(mu,(W3,W4)); rng=np.random.default_rng(100+seed); y=rng.normal(size=2*n)*.02
            if seed==0 and lam==1:
                e=rng.normal(size=2*n)*1e-6; print("terms",inf,"gradient check",(V(y*5+e)[0]-V(y*5-e)[0])/2,V(y*5)[1]@e)
            t=time.time(); big=[]
            def cb(y):
                if (y@y)>6: big.append(1); raise StopIteration
            r=minimize(V,y,jac=True,method="L-BFGS-B",callback=cb,options=dict(maxiter=4000,ftol=1e-15,gtol=1e-8,maxcor=30))
            a=(r.x[:n]**2+r.x[n:]**2); o=np.argsort(-a)[:14]
            print("lambda",lam,"seed",seed,"x",round(float(a.sum()),3),"V/g2",round(float(r.fun),5),"grad",f"{np.abs(r.jac).max():.0e}","left the region" if a.sum()>5.5 else "stops",round(time.time()-t,1),"s",[(int(ids[v[i]]),round(float(a[i]),3)) for i in o if a[i]>.004],flush=True)
            pickle.dump((r.x,seed,lam),open(f"local/rest/stop_{lam}_{seed}.pkl","wb"))
