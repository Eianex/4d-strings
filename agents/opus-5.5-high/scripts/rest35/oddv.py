# ruff: noqa
from wide import *
from build_readafter import simple
on={488:.355/2,489:.355/2,430:.089,439:.089,433:.089,434:.089,461:.149,132:.14}
mu3=d["m"]; zero=np.flatnonzero(Q.hand==0); S_=d["sel"][0][1]; B=[("SU(%d)"%int((1+np.sqrt(1+4*len(X)))/2),X) for X in simple(d["roots"])]
occ=np.array([on.get(int(i),0) for i in ids]); D1=p.T@occ
K1=sum(occ[i]*Q.contact(int(ids[i]),zero) for i in np.flatnonzero(occ))
# D from the equations along the valley: solve least energy sizes at each x is in valley.py; here contact only and with D of x=.42
o=np.argsort(d["mz"]+.42*K1); seen=set()
for i in o:
    k=(round(float(d["mz"][i]),4),round(float(K1[i]),3))
    if k in seen: continue
    seen.add(k); q=Q.p[zero[i]]
    print("odd",int(zero[i]),"origin",k[0],"contact per x",k[1],"zero at x",round(-k[0]/k[1],3) if k[1]<0 else "-","colour",bool(np.abs(q@S_[0])>1e-6 or np.abs(q@S_[1])>1e-6),"weak",bool(np.abs(q@S_[3])>1e-6),"Y",round(float(H.Case(d,S_).y[0]*0+ (q@( S_[2]-(S_[2]@S_[0])*(2*S_[0]+S_[1])/3-(S_[2]@S_[1])*(S_[0]+2*S_[1])/3-(S_[2]@S_[3])*S_[3]/2))),3),"feels",[nm for nm,X in B if np.abs(X@q).max()>1e-6])
    if len(seen)>7: break
