# ruff: noqa
"""as bottom.py with every field without SU(4) and SU(8) charge, Higgses of both kinds included: V of fall.py on the larger set"""
import sys,fall,itertools,collections
from fall import *
four=[X for X in H.simple(d["roots"])] if hasattr(H,"simple") else None
from build_readafter import simple
big=[X for X in simple(np.array(d["roots"])) if len(X)>2]
v2=np.flatnonzero(~np.any([np.abs(p@X.T).max(1)>1e-6 for X in big],0)); print("fields",len(v2),"of them not neutral",int((~c.neutral[v2]).sum()))
h=np.random.default_rng(3).integers(-2**40,2**40,wp.shape[1]); hh=wp@h; od=np.argsort(hh); hs=hh[od]; U=set(v2.tolist()); PR={}
for m_ in (2,3):
    sub=np.array(list(itertools.combinations_with_replacement(v2.tolist(),m_)),dtype=np.int32); S_=hh[sub].sum(1); lo,hi=np.searchsorted(hs,-S_,"left"),np.searchsorted(hs,-S_,"right")
    PR[m_+1]={tuple(sorted((*sub[k].tolist(),int(od[m])))) for k in np.flatnonzero(hi>lo) for m in range(lo[k],hi[k]) if int(od[m]) in U and ok(z[[*sub[k],od[m]]].sum(0))==2}
print("products",{k:len(x) for k,x in PR.items()})
n=len(v2); ix={int(a):k for k,a in enumerate(v2)}; E=[]
for r in np.round(72*np.array(RT)).astype(np.int64):
    pr=[(ix[a],ix[b]) for a in map(int,v2) for b in at.get(tuple((wp[a]-r).tolist()),()) if b in ix and comp[a]==comp[b]]
    if pr: E.append(pr)
Pv=p[v2]; Pv=Pv[:,np.abs(Pv).max(0)>1e-9]
fall.v,fall.n,fall.ix,fall.E,fall.Pv,fall.P34=v2,n,ix,E,Pv,PR; fall.EE=[(np.array([a for a,_ in q]),np.array([b for _,b in q])) for q in E]
mu=d["m"][v2]; w2=~c.neutral[v2]
if __name__=="__main__":
    print("SU(2) roots",len(E))
    for lam in map(float,sys.argv[1].split(",")):
        for k in range(int(sys.argv[2])):
            W3,W4,inf=build(k%3,lam); V=energy(mu,(W3,W4)); rng=np.random.default_rng(k); y=rng.normal(size=2*n); y*=(.05 if k%2 else .3)/np.sqrt(y@y)
            def Uf(y,R=.42):
                a,b=V(y); e=max(0,y@y-R); return a+5*e*e,b+20*e*y
            r=minimize(Uf,y,jac=True,method="L-BFGS-B",options=dict(maxiter=6000,ftol=1e-17,gtol=1e-9,maxcor=40))
            f=r.x[:n]+1j*r.x[n:]; a=np.abs(f)**2; x=a.sum()
            t=collections.Counter()
            for i in range(n): t[int(ids[np.flatnonzero(comp==comp[v2[i]])[0]])]+=a[i]/x
            print("lambda",lam,k,inf if k<1 else "",round(float(r.fun),5),"x",round(x,3),"weak part",round(float(a[w2].sum()/x),3),{k_:round(float(q),3) for k_,q in t.most_common(9) if q>.01},flush=True)
