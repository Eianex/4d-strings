# ruff: noqa: E501, E701, E702, E731, E741, B007, B905
"""necessary condition of forces: light pairs of each kind at MR v^t, t = 0, 1/2, 1 freely by kind; the others at M"""
import collections
import itertools
import pickle
import sys

sys.path.insert(0,"agents/opus-5.5-high/scripts")
import numpy as np
from build_nolock_hand import MS, SM, A, above

PU=dict(d=(2/9,0,1/3),L=(1/3,1/3,0),Q=(1/9,1,2/3),u=(8/9,0,1/3),e=(2/3,0,0))
S=lambda **k: 2*sum(n*np.array(PU[a]) for a,n in k.items())
B={"(6,1,1;1)":((2/3,0,0),S(d=1)),"(4,1,2;1)":((4/3,0,8/3),S(d=1,u=1,e=1)),"(4b,1,2;1)":((4/3,0,8/3),S(d=1,u=1,e=1)),"(1,2,2;1)":((0,2/3,2/3),S(L=1)),"(4,2,1;1)":((4/3,8/3,0),S(Q=1,L=1)),"(4b,2,1;1)":((4/3,8/3,0),S(Q=1,L=1)),"(1,1,2;1)":((0,0,1/3),S(e=.5)),"(1,2,1;1)":((0,1/3,0),(0,1/3,0))}
def bound(names,left,eight=2,ts=(0,.5,1)):
    K=[(n,B[a]) for (a,_c,_x,_y),n in zip(names,left) if n and a in B]
    q=np.arange(350,850,10)/50; MR=10**q
    a=np.array([[A[0]*5/3-41/6/(2*np.pi)*0,A[1],A[2]]]*len(q))
    a=np.array([A[0]*5/3,A[1],A[2]])-np.outer(np.log(MR/91.19),np.array([SM[0]*5/3,SM[1],SM[2]]))/(2*np.pi)
    lg=np.log(MS/MR)[:,None]; best=99,0
    for t in itertools.product(ts,repeat=len(K)):
        z=a.copy(); up=np.array(above(),float)
        for (n,(hi,lo)),y in zip(K,t):
            m=np.minimum(y*lg, np.log(MR/1e3)[:,None])
            z=z-n*np.array(lo)*np.maximum(m,0)/(2*np.pi); up=up+n*np.array(hi)
        r=np.stack([z[:,2],z[:,1],z[:,0]-2/3*z[:,2]],1)-lg*up/(2*np.pi)
        e=8/3*eight; u=r.mean(1)/(1+e/78); w=r.copy(); w[:,2]-=e/(2*np.pi)*np.minimum(2*np.pi*np.maximum(u,0)/26,lg[:,0])
        h=(w.max(1)-w.min(1))/2; i=int(h.argmin())
        if h[i]<best[0]: best=float(h[i]),float(MR[i]),t
    return best
if __name__=="__main__":
    names,o=pickle.load(open(sys.argv[1],"rb")); u=collections.Counter(x[2] for x in o)
    out={}
    for l,n in u.items(): out[l]=bound(names,l)
    pickle.dump(out,open(sys.argv[1].replace("every","bound"),"wb"))
    print([a[0] for a in names])
    print("points",len(o),"kinds",len(u),"kinds under 1:",sum(b[0]<1 for b in out.values()),"points under 1:",sum(n for l,n in u.items() if out[l][0]<1), "under 2:",sum(n for l,n in u.items() if out[l][0]<2))
    for l,b in sorted(out.items(),key=lambda z:z[1][0])[:15]: print(l,u[l],b)
