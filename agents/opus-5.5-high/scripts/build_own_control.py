# ruff: noqa
"""build-own: control of the four-scalar amplitude against D + F on 59 ordinary pairs, and mixtures of the four doublet species against D alone"""
import numpy as np, build_own as O
from types import SimpleNamespace
from build_phi4 import Four
Q=Four(9); V=Q.V; p=V.p
F3={frozenset(x) for t in V.three for x in __import__('itertools').combinations(t,2)}
rng=np.random.default_rng(1); m=0;n=[0,0]
for k in range(60):
    i,j=(V.three[rng.integers(len(V.three))][:2] if k%2 else rng.integers(0,len(V.F),2))
    if i==j: continue
    a,b=int(V.F[i]),int(V.F[j]); w=float(frozenset((i,j)) in F3); 
    if abs(p.b[a]@p.b[b])>1.01 and not w: continue
    e=O.pair(Q,a,b)[0]; d=e-w-p.b[a]@p.b[b]/2; n[int(w)]+=1
    if abs(d)>1e-3: print("off",a,b,e,w,p.b[a]@p.b[b])
    m=max(m,abs(d))
print("control K = p.p/2+F2",n,m)
for a in (46,679,99,1): 
    print("self",a,O.pair(Q,a,a)[0])
j,i,e,r=next(x for x in V.E if np.abs(x[3]@V.g.all.T).max()>1e-6)
print("root neighbours",[O.pair(Q,int(V.F[x]),int(V.F[y]))[0] for x,y in list(zip(j,i))[:3]])
def M(h,idx,grp,size=1e-4,ratio=-.5):
    v,s=Q.V,Q.sign; Q.V,Q.sign=SimpleNamespace(F=np.array(idx)),np.ones(len(idx))
    z=Q.matrix(np.array(h,complex),grp,size=size,ratio=ratio); Q.V,Q.sign=v,s; return z
A=[264,280,296,312];B=[252,268,284,300]
np.set_printoptions(precision=3,suppress=True,linewidth=150)
for h in ([1,1,0,0],[1,1j,0,0],[1,0,1,0],[1,1,1,1]):
    h=np.array(h,complex);h/=np.linalg.norm(h)
    u=abs(h)**2; D=np.diag(p.b[B]@(u@p.b[A])/2)
    X=M(h,A,B); print("background",h); print("amplitude - D diagonal"); print(X-D)
