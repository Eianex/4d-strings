# ruff: noqa
from mc1 import *
import itertools
def flipped(o,secs,seed,size=12000):
    """two twist fields: average over the signs of all points w_i, which leave the density alone: takes out singular terms odd under w -> -w"""
    acc,n=v.table(o),len(o)-3; keys=list(acc); s=mc.Sampler(n,(0,1,-1),True,np.random.default_rng(seed)); nmz,C=[x[0] for x in keys[0]],np.array([acc[k] for k in keys]); Lq,Rq=(np.array([[x[i] for x in k] for k in keys]) for i in (1,2)); r,t=[],time.time()
    while time.time()-t<secs or len(r)<8:
        z,d=s.draw(size); f=0
        for e in itertools.product((1,-1),repeat=n):
            q=[a*b for a,b in zip(e,z)]; lg=np.log(np.array([co.factor([np.ones(size,complex),*q,np.zeros(size,complex)],x) for x in nmz])+0j); f=f+(C[:,None]*np.exp(Lq@lg+Rq@np.conj(lg))).sum(0)
        f=f/d/2**n; r.append(np.where(np.isfinite(f),f,0).real.mean())
    r=np.array(r)/(2*np.pi*LAM)**n; return float(r.mean()),float(r.std()/np.sqrt(len(r)-1))
def go(w,secs,seed=1):
    A=arr(w); seen=[]; R=[]
    for a in A:
        if a[2] in seen: continue
        seen.append(a[2]); q=flipped(a[4],secs,seed); R.append(q); print(w,'arrangement',a[2],'margin',a[0],f'{q[0]:+.4f} +- {q[1]:.4f}',flush=True)
    return R
if __name__=='__main__':
    go('79.1 108.3 15.0 17.0 37.0 89.1',5.); go('39.1 101.0 15.0 17.0 80.1 89.1',7.); go('39.1 101.0 15.0 17.1 80.0 89.1',4.); go('112.2 101.0 17.1 80.0 80.1 89.1',7.)
