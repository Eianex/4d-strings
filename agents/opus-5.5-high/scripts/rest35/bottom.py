# ruff: noqa
from fall import *
mu=d["m"][v]; best=None
for k in range(8):
    W3,W4,_=build(k%2,1.); V=energy(mu,(W3,W4)); rng=np.random.default_rng(k); y=rng.normal(size=2*n); y*=.3/np.sqrt(y@y)
    def U(y,R=.42):
        a,b=V(y); e=max(0,y@y-R); return a+5*e*e,b+20*e*y
    r=minimize(U,y,jac=True,method="L-BFGS-B",options=dict(maxiter=6000,ftol=1e-17,gtol=1e-9,maxcor=40))
    f=r.x[:n]+1j*r.x[n:]; a=np.abs(f)**2; x=a.sum(); D=Pv.T@a; F=0
    print(k,round(float(r.fun),5),"x",round(x,3),"mass part / x",round(float(mu@a/x),4),"D^2/2",f"{D@D/2:.1e}","rest (roots and F)",f"{V(r.x)[0]-mu@a-D@D/2:.1e}",[(int(ids[v[i]]),round(float(a[i]/x),3),round(float(mu[i]),4)) for i in np.argsort(-a) if a[i]>.01*x],flush=True)
