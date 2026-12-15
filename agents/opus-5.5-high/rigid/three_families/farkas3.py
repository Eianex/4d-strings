# ruff: noqa  -- exploratory scratch script (notes/rigid-three-families.md); run from the repo root
exec(open('agents/opus-5.5-high/rigid/three_families/t7.py').read())
import numpy as np
from scipy.optimize import linprog
Lf=list(d['L'])
def ip(q,a): return dot(QG[q],a)
col=(chains[0][0],chains[0][1])
ws=sorted({q for q,t,r,n in fields if all(ip(q,b)==0 for b in col)})
# y as a dual vector v: value on q = <q,v> = dot(QG[q],v). Restrict v to span(U, X) where X = SU7 U(1) commuting with SU(3)xSU(4)
U=sv.nullspace([d['RG'][r] for ch in chains for r in ch],22)
ch=chains[0]
X=[sum(c*a[j] for c,a in zip((4,8,12,9,6,3),ch)) for j in range(22)]
basis=U+[X]
A=[[dot(QG[q],v) for v in basis] for q in ws]
LL=[dot([sum(Lf[i]*d['gi'][i][j] for i in range(22)) for j in range(22)],v) for v in basis]
res=linprog(np.zeros(len(basis)),A_ub=-np.array(A,dtype=float),b_ub=np.zeros(len(ws)),A_eq=np.array([LL],dtype=float),b_eq=[1.0],bounds=[(None,None)]*len(basis),method='highs')
print(res.status, res.x)
x=res.x
act=[k for k in range(len(ws)) if abs(np.dot(np.array(A[k],dtype=float),x))<1e-9]
rows=[A[k]+[F(0)] for k in act]+[LL+[F(1)]]
R,piv=sv.rref(rows,len(basis)+1)
print('pivots',piv)
sol=[F(0)]*len(basis)
for i,p in enumerate(piv): sol[p]=R[i][-1]
print(sol)
vals=[dot(a,sol) for a in A]
print('min', min(vals), 'L', dot(LL,sol))
y=[sum(s*b[j] for s,b in zip(sol,basis)) for j in range(22)]
print('y',y)
print('y on L', dot([sum(Lf[i]*d['gi'][i][j] for i in range(22)) for j in range(22)],y))
