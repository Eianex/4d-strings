# ruff: noqa
"""rest points with x < 0.42: descents from many points of the ball with a wall outside"""
from fall import *
mu=d["m"][v]; lamb=float(sys.argv[1]); res=collections.Counter(); sel=[]; t0=time.time(); k=0
while time.time()-t0<float(sys.argv[2]):
    W3,W4,_=build(k%5,lamb); V=energy(mu,(W3,W4)); rng=np.random.default_rng(1000+k); on=rng.random(n)<rng.choice([.1,.3,1.]); y=rng.normal(size=2*n)*np.r_[on,on]; y*=np.sqrt(rng.uniform(.01,.42)/(y@y))
    def U(y):
        a,b=V(y); e=max(0,y@y-.42); return a+5*e*e,b+20*e*y
    r=minimize(U,y,jac=True,method="L-BFGS-B",options=dict(maxiter=3000,ftol=1e-16,gtol=1e-7,maxcor=30)); x=r.x@r.x; res["inside" if x<.4199 else "wall"]+=1; sel.append((round(float(r.fun),4),round(float(x),3))); k+=1
print("lambda",lamb,res,sorted(sel)[:3],sorted(sel)[-3:],[s_ for s_ in sel if s_[1]<.4199][:6])
