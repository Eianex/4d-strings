# ruff: noqa
"""the descents that ended inside: shake them a little and let them go again"""
from fall import *
mu=d["m"][v]; res=collections.Counter(); t0=time.time()
for lamb in (1.,3.,10.):
    for k in range(34):
        if time.time()-t0>85: break
        W3,W4,_=build(k%5,lamb); V=energy(mu,(W3,W4)); rng=np.random.default_rng(1000+k); on=rng.random(n)<rng.choice([.1,.3,1.]); y=rng.normal(size=2*n)*np.r_[on,on]; y*=np.sqrt(rng.uniform(.01,.42)/(y@y))
        def U(y):
            a,b=V(y); e=max(0,y@y-.42); return a+5*e*e,b+20*e*y
        go=lambda y: minimize(U,y,jac=True,method="L-BFGS-B",options=dict(maxiter=6000,ftol=1e-17,gtol=1e-9,maxcor=30))
        r=go(y); x=r.x@r.x; w="wall"
        if x<.4199:
            r=go(r.x+rng.normal(size=2*n)*.003); x=r.x@r.x; w="inside, shaken: wall" if x>.4199 else "inside, shaken: inside"
        res[lamb,w,round(float(r.fun),3)]+=1
print(sorted(res.items()))
