# ruff: noqa
from wide import *
for R in (.1,.2,.42,1,2,4):
    W3,W4,_=build(0,1.); V=energy(mu,(W3,W4)); rng=np.random.default_rng(1); y=rng.normal(size=2*n); y*=np.sqrt(R/(y@y))
    def Uf(y):
        a,b=V(y); e=max(0,y@y-R); return a+20*e*e,b+80*e*y
    r=minimize(Uf,y,jac=True,method="L-BFGS-B",options=dict(maxiter=9000,ftol=1e-17,gtol=1e-9,maxcor=40)); f=r.x[:n]+1j*r.x[n:]; a=np.abs(f)**2; x=a.sum(); t=collections.Counter()
    for i in range(n): t[int(ids[np.flatnonzero(comp==comp[v2[i]])[0]])]+=a[i]/x
    print("R",R,"x",round(x,3),"V/g2",round(float(V(r.x)[0]),4),"D^2/2",round(float((Pv.T@a)@(Pv.T@a)/2),5),"weak part",round(float(a[w2].sum()/x),3),{k_:round(float(q),3) for k_,q in t.most_common(10) if q>.01},flush=True)
